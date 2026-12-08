"""Supplementary audit of profile-grid resolution and covariance assumptions."""
import json
from pathlib import Path

import numpy as np

from identifiability import (
    ACTIVE, NAMES, Fit, fit_spectrum, information, jacobian, profile_region, spectrum, whitening,
)
from phase3_analysis import profile_rows, write_csv
from phase3_design import covariance
from phase3_summary import cases, read
from ppc_audit import TEMPERATURES, read_spectra

ROOT=Path("results/phase3")
OUT=ROOT/"controls"
CFG=json.loads(Path("configs/phase3.json").read_text())
BLOCKS=sorted(path for path in (ROOT/"confirmatory").iterdir() if path.is_dir())


def refine():
    summaries, evaluations, starts=[],[],[]
    for block in BLOCKS:
        manifest=cases(block)
        profiles=read(block/"profiles.csv")
        with np.load(block/"observations_and_predictions.npz") as arrays:
            data,offsets=arrays["samples"],arrays["offsets"]
        for position,row in enumerate(manifest):
            if row.get("profile_state") not in ("open","closed"):
                continue
            case=row["case_id"]
            cells=[p for p in profiles if p["case_id"]==case]
            grid=np.array([float(p["fixed_value"]) for p in cells])
            costs=np.array([float(p["cost"]) for p in cells])
            minimum=costs.min()
            target=minimum+CFG["profile_delta_chisq"]
            anchor=np.array([float(x) for x in row["fitted_params"].split()])
            samples=data[offsets[position]:offsets[position+1]]
            f=samples[:,0]
            y=samples[:,10]-1j*samples[:,11]
            model=row["fit_model"]
            _,white=whitening(covariance(f,float(row["noise_sd"]),row["fit_covariance"]))
            lo0,hi0,state,pieces=profile_region(grid,costs)
            center=int(np.argmin(costs))
            revised=[]
            for side,boundary in ((-1,lo0),(1,hi0)):
                j=center
                while 0<=j+side<len(grid) and costs[j+side]<=target:
                    j+=side
                if not 0<=j+side<len(grid):
                    revised.append(grid[j])
                    continue
                inside,outside=grid[j],grid[j+side]
                for iteration in range(7):
                    fixed=(inside+outside)/2
                    fit=fit_spectrum(f,y,model,white,fixed=(2,fixed),anchor=anchor)
                    evaluations.append(dict(case_id=case,side=side,iteration=iteration,fixed=fixed,
                                            new_cost=fit.cost,reference_minimum=minimum,success=np.isfinite(fit.cost)))
                    starts.extend(dict(case_id=case,side=side,iteration=iteration,**x) for x in fit.starts)
                    if not np.isfinite(fit.cost):
                        inside=outside=np.nan
                        break
                    if fit.cost<=target:
                        inside=fixed
                    else:
                        outside=fixed
                revised.append((inside+outside)/2)
            lo,hi=revised
            truth=float(row["log10_tau_peak"])
            summaries.append(dict(case_id=case,coarse_width=hi0-lo0,refined_width=hi-lo,state=state,
                                  regions=pieces,coarse_contains=lo0<=truth<=hi0,
                                  refined_contains=lo<=truth<=hi,refinement_success=np.isfinite(lo+hi)))
    for name,rows in (("profile_refinement",summaries),("profile_refinement_calls",evaluations),
                      ("profile_refinement_starts",starts)):
        write_csv(OUT/f"{name}.csv",rows)


def covariance_control():
    rows=[]
    for block in BLOCKS:
        for row in cases(block):
            if not row["profile_preselected"]=="True":
                continue
            model=row["generating_model"]
            params=np.array([float(row[name]) for name in NAMES])
            active=ACTIVE[model]
            # A common log design isolates covariance from spacing.
            f=np.geomspace(1,1e5,34)
            j=jacobian(f,params,model)
            for mode in ("iid","unequal_iid","ar06","ar085","cross_component"):
                if mode=="unequal_iid":
                    c=covariance(f,.002,"iid")
                    scales=np.r_[np.full(len(f),2.),np.ones(len(f))]
                    c=c*np.outer(scales,scales)
                else:
                    c=covariance(f,.002,mode)
                _,white=whitening(c)
                z=white(j)
                _,s,vh=np.linalg.svd(z,full_matrices=False)
                correlation=""
                if (3 in active and 4 in active and s[-1]>0 and s[0]/s[-1]<1e8):
                    cov=(vh.T/s**2)@vh
                    i,k=active.index(3),active.index(4)
                    correlation=cov[i,k]/np.sqrt(cov[i,i]*cov[k,k])
                rows.append(dict(case_id=row["case_id"],model=model,mode=mode,
                                 alpha_beta_correlation=correlation,**information(z,active)))
    write_csv(OUT/"paired_covariance_information.csv",rows)


def joint_profile():
    f=np.geomspace(1,1e5,34)
    params=np.array([2.45,-.5,-3.,.68,.47,-10.5])
    lower,white=whitening(covariance(f,.002,"ar06"))
    noise=lower@np.random.default_rng(581).normal(size=2*len(f))
    y=spectrum(f,params,"HN+DC")+noise[:len(f)]-1j*noise[len(f):]
    best=fit_spectrum(f,y,"HN+DC",white)
    records,starts=[],[]
    if not np.isfinite(best.cost):
        raise RuntimeError("The illustrative fit failed.")
    for parameter in ACTIVE["HN+DC"]:
        profile_rows("supplementary_HN+DC",f,y,"HN+DC",white,best,records,starts,CFG,target=parameter)
    write_csv(OUT/"all_parameters_profiles.csv",records)
    write_csv(OUT/"all_parameters_starts.csv",starts)


def decisions():
    experiments={
        "confirmatory":[r for block in BLOCKS for r in cases(block)],
        "ablation":cases(ROOT/"ablation"),
    }
    rows=[]
    for name,experiment in experiments.items():
        profiled=[r for r in experiment if r["profile_preselected"]=="True"]
        for width in (.05,.10,.20,.30,.50):
            accepted=[r for r in profiled if r.get("profile_state")=="closed"
                      and int(r["profile_regions"])==1 and float(r["p_value"])>=.01
                      and float(r["profile_beats_free_cost"])<=1e-3 and float(r["profile_width"])<=width]
            wrong=sum(r["recovery_success"]!="True" for r in accepted)
            rows.append(dict(study=name,width_threshold=width,profiled=len(profiled),accepted=len(accepted),
                             wrong_accepted=wrong,accepted_risk=wrong/len(accepted) if accepted else "",
                             rejected=len(profiled)-len(accepted)))
    a=experiments["ablation"]
    pairs={(r["system_id"],r["draw"]):r for r in a if r["arm"]=="matched"}
    for case in [r for r in a if r["arm"]=="instrument_step" and float(r["max_instrument_bias"])>0]:
        match=pairs[case["system_id"],case["draw"]]
        rows.append(dict(study="step_exposed",case_id=case["case_id"],
                         change_abs_error=float(case["abs_error_decades"])-float(match["abs_error_decades"])))
    write_csv(OUT/"threshold_and_step_sensitivity.csv",rows)


def retry_ppc():
    f, data = read_spectra(Path("data/dryad_ppc.zip"))
    temp = 319
    y = data[:,TEMPERATURES.index(temp)]
    mask = (f>=1)&(f<52916)
    x,z = f[mask],y[mask]
    _,white=whitening(covariance(x,CFG["experimental_reference_sigma"],"iid"))
    rows, starts = [], []
    base={r["case_id"]:r for r in read(ROOT/"ppc/ppc_parametric_stability.csv")}
    all_profiles=read(ROOT/"ppc/ppc_profiles.csv")
    for model in ("HN","HN+DC"):
        case=f"ppc-{temp}-conservative-{model}"
        cells=[r for r in all_profiles if r["case_id"]==case and r["target"]=="log10_tau_peak"
               and float(r["bounds_extra"])==2.]
        anchor=np.array([float(v) for v in base[case]["parameters"].split()])
        for row in cells:
            value=float(row["fixed_value"])
            old=float(row["cost"])
            new=old
            if row["success"]=="False":
                fit=fit_spectrum(x,z,model,white,fixed=(2,value),anchor=anchor,max_nfev=1200)
                new=fit.cost
                starts.extend(dict(case_id=case,fixed_value=value,**record) for record in fit.starts)
            rows.append(dict(case_id=case,fixed_value=value,old_cost=old,revised_cost=new))
    write_csv(OUT/"ppc_profile_far_tail_retry.csv",rows)
    write_csv(OUT/"ppc_profile_far_tail_starts.csv",starts)


if __name__=="__main__":
    OUT.mkdir(parents=True,exist_ok=True)
    refine()
    covariance_control()
    joint_profile()
    decisions()
    retry_ppc()

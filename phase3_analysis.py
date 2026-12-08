"""Run the preregistered CPU identifiability experiments and preserve all outcomes."""
import argparse
import csv
import hashlib
import json
import platform
import resource
import subprocess
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy
from scipy.stats import chi2, qmc

from identifiability import (
    ACTIVE, NAMES, SCALES, bounds, fit_spectrum, information, jacobian, profile_cost,
    profile_region, spectrum, stack, whitening,
)
from phase3_design import ablation_design, contributions, covariance, primary_design, truth_record
from ppc_audit import TEMPERATURES, read_spectra

CONFIG=Path("configs/phase3.json")


def write_csv(path, rows):
    fields=list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w",newline="") as stream:
        w=csv.DictWriter(stream,fieldnames=fields,lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def metrics(f,params,model,white):
    j=jacobian(f,params,model)
    active=ACTIVE[model]
    # Raw columns are for epsilon, strength, peak time, shapes, conductivity.
    raw_scales=np.array([1.,np.log(10)*10.**params[1],np.log(10)*10.**params[2],
                         1.,1.,np.log(10)*10.**params[5]])
    n=len(f)
    views={"raw_physical":j/raw_scales[list(active)],"transformed":j,
           "scaled":j*SCALES[list(active)],"whitened":white(j),
           "whitened_scaled":white(j)*SCALES[list(active)],"real_only":j[:n],
           "loss_only":j[n:]}
    return [dict(matrix=label,parameters=" ".join(NAMES[i] for i in active),
                 target_coordinate_unit=("seconds" if label=="raw_physical" else "decades"),
                 **information(value,active)) for label,value in views.items()]


def log_starts(rows,case_id,stage,records,fixed=""):
    rows.extend(dict(case_id=case_id,stage=stage,fixed=fixed,**r) for r in records)


def profile_rows(case_id, f, y, model, white, best, profile_out, starts, cfg, target=2, extra=2.):
    try:
        grid, fits=profile_cost(f,y,model,white,best,target=target,extra=extra)
    except ValueError as error:
        profile_out.append(dict(case_id=case_id,target=NAMES[target],bounds_extra=extra,
                                fixed_value="",cost="",success=False,message=str(error)))
        return np.nan,np.nan,"failed",0,0.
    score=np.array([fit.cost for fit in fits])
    for val,fit in zip(grid,fits,strict=True):
        log_starts(starts,case_id,f"profile-{NAMES[target]}-bounds-{extra}",fit.starts,val)
        profile_out.append(dict(case_id=case_id,target=NAMES[target],bounds_extra=extra,
                                fixed_value=val,cost=fit.cost,success=np.isfinite(fit.cost)))
    lo,hi,state,pieces=profile_region(grid,score,cfg["profile_delta_chisq"])
    improvement=best.cost-np.min(score)
    return lo,hi,state,pieces,improvement


def classify(low,high,state,pieces,p_value,improvement,cfg):
    if state!="closed" or pieces!=1 or improvement>1e-3 or not np.isfinite(p_value):
        return "abstain"
    if p_value<cfg["practical_misfit_p_threshold"] or high-low>cfg["abstention_width_decades"]:
        return "abstain"
    return "identifiable" if high-low<=cfg["candidate_profile_width_decades"] else "weak"


def evaluate(items,out,cfg):
    manifests,results,start_rows,profile_out,local_rows=[],[],[],[],[]
    sample_rows=[]
    for info,f,params,seed,do_profile in items:
        case=info["case_id"]
        gen=info["generating_model"]
        model=info["fit_model"]
        arm=info["arm"]
        level=info["noise_sd"]
        true_cov=covariance(f,level,info["noise_mode"])
        fit_cov=covariance(f,level,info["fit_covariance"])
        rng=np.random.default_rng(seed)
        lower,_=whitening(true_cov)
        z=lower@rng.normal(size=2*len(f))
        if arm=="noise_free":
            z.fill(0)
        random=z[:len(f)]-1j*z[len(f):]
        latent,discrepancy,bias=contributions(f,params,gen,arm)
        y=latent+discrepancy+bias+random
        retained=np.ones(len(f),dtype=bool)
        if arm=="missing_band":
            retained[len(f)//3:2*len(f)//3]=False
        count=int(retained.sum())
        observation_mask=np.r_[retained,retained]
        _,white=whitening(fit_cov[np.ix_(observation_mask,observation_mask)])
        f_obs,y_obs=f[retained],y[retained]
        fit=fit_spectrum(f_obs,y_obs,model,white)
        log_starts(start_rows,case,"fit",fit.starts)
        truth=truth_record(params,gen)
        manifests.append(dict(**info,**truth,retained=count,profile_preselected=do_profile,
                              max_discrepancy=np.max(np.abs(discrepancy)),max_instrument_bias=np.max(np.abs(bias))))
        success=np.isfinite(fit.cost)
        row=dict(case_id=case,success=success,fit_loss=fit.cost,
                 fitted_params=" ".join(map(str,fit.params)),failure_starts=sum(not r["success"] for r in fit.starts),
                 recovery_success=False,profile_state="failed" if do_profile and not success else "not_sampled",
                 decision="abstain" if do_profile and not success else "")
        fitted=spectrum(f,fit.params,model) if success else np.full(len(f),complex(np.nan,np.nan))
        if success:
            error=fit.params[2]-params[2]
            df=2*count-len(ACTIVE[model])
            p_value=chi2.sf(fit.cost,df) if df>0 else np.nan
            observed_edge=np.argmax(-y_obs.imag) in (0,len(y_obs)-1)
            lo_bound, hi_bound=bounds(f_obs)
            active=ACTIVE[model]
            bound_hits=sum(np.any(np.isclose(fit.params[i],[lo_bound[i],hi_bound[i]],rtol=0,atol=1e-5))
                           for i in active)
            row.update(error_decades=error,abs_error_decades=abs(error),
                       recovery_success=abs(error)<=cfg["target_error_decades"],shape_or_other_bounds=bound_hits,
                       rmse_latent_real=np.sqrt(np.mean((fitted-latent).real**2)),
                       rmse_latent_loss=np.sqrt(np.mean((fitted-latent).imag**2)),
                       p_value=p_value, observed_edge_max=observed_edge)
            if do_profile:
                lo,hi,state,pieces,improvement=profile_rows(
                    case,f_obs,y_obs,model,white,fit,profile_out,start_rows,cfg,
                )
                decision=classify(lo,hi,state,pieces,p_value,improvement,cfg)
                row.update(profile_low=lo,profile_high=hi,profile_width=hi-lo,profile_regions=pieces,
                           profile_state=state,profile_beats_free_cost=improvement,
                           nominal_truth_in_set=lo<=params[2]<=hi,decision=decision,
                           false_confidence=decision!="abstain" and not row["recovery_success"])
        if info["split"]!="ablation" or arm=="matched":
            _,truth_white=whitening(true_cov[np.ix_(observation_mask,observation_mask)])
            local_rows.extend(dict(case_id=case,**r) for r in metrics(f_obs,params,gen,truth_white))
        results.append(row)
        # Flat arrays have the same row order as the manifest, with retained explicit.
        sample_rows.append(np.c_[f,retained,latent.real,-latent.imag,discrepancy.real,-discrepancy.imag,
                                 bias.real,-bias.imag,random.real,-random.imag,y.real,-y.imag,
                                 fitted.real,-fitted.imag])
    for name,rows in (("manifest",manifests),("recovery",results),("optimizer_starts",start_rows),
                      ("profiles",profile_out),("local_information",local_rows)):
        if rows:
            write_csv(out/f"{name}.csv",rows)
    columns="frequency_hz retained forward_real forward_loss discrepancy_real discrepancy_loss bias_real bias_loss noise_real noise_loss observed_real observed_loss fitted_real fitted_loss"
    np.savez_compressed(out/"observations_and_predictions.npz",columns=np.array(columns.split()),
                        case_ids=np.array([r["case_id"] for r in manifests]),
                        offsets=np.r_[0,np.cumsum([len(r) for r in sample_rows])],
                        samples=np.concatenate(sample_rows))
    print(f"{out.name}: {len(manifests)} fits, {len(profile_out)} profile points",flush=True)


def sampling_coverage(cfg,out):
    rows=[]
    for n in (64,128,256,512,1024):
        for seed in (17,33,81,93):
            engines={"sobol":qmc.Sobol(5,scramble=True,seed=seed),
                     "latin_hypercube":qmc.LatinHypercube(5,seed=seed)}
            draws={name:engine.random(n) for name,engine in engines.items()}
            draws["monte_carlo"]=np.random.default_rng(seed).uniform(size=(n,5))
            for name,x in draws.items():
                hist,_=np.histogramdd(x[:,:2],bins=(8,8),range=((0,1),(0,1)))
                rows.append(dict(method=name,cases=n,seed=seed,centered_discrepancy=qmc.discrepancy(x),
                                 occupied_2d_bins=np.count_nonzero(hist),max_bin_count=np.max(hist)))
    write_csv(out/"sampling_coverage.csv",rows)


def ppc_experiment(cfg,out):
    from phase21 import SUSPECT_HZ
    f,data=read_spectra(Path("data/dryad_ppc.zip"))
    primary=(f>=1)&(f<=1e5)
    flagged=np.isin(f,SUSPECT_HZ)
    conservative=primary&(f<SUSPECT_HZ[0])
    windows={"primary":primary,"primary_drop_flagged":primary&~flagged,"conservative":conservative,
             "full":np.ones(len(f),dtype=bool),"full_drop_flagged":~flagged}
    rows,profiles,starts,heldout=[],[],[],[]
    for temp,y in zip(TEMPERATURES,data.T,strict=True):
        for name,mask in windows.items():
            for model in ("HN","HN+DC"):
                case=f"ppc-{temp}-{name}-{model}"
                x,s=f[mask],y[mask]
                _,white=whitening(covariance(x,cfg["experimental_reference_sigma"],"iid"))
                fit=fit_spectrum(x,s,model,white)
                log_starts(starts,case,"fit",fit.starts)
                result=dict(case_id=case,temperature_K=temp,window=name,model=model,n=len(x),
                            success=np.isfinite(fit.cost),cost=fit.cost,holdout=False)
                if result["success"]:
                    result.update(peak_hz=1/(2*np.pi*10.**fit.params[2]),log10_tau_peak=fit.params[2],
                                  parameters=" ".join(map(str,fit.params)))
                    for extra in (2.,3.) if temp in (319,324) and name=="conservative" else (2.,):
                        lo,hi,state,pieces,imp=profile_rows(case,x,s,model,white,fit,profiles,starts,cfg,extra=extra)
                        result.update({f"width_{int(extra)}":hi-lo,f"profile_{int(extra)}":state,
                                       f"profile_regions_{int(extra)}":pieces,f"profile_improvement_{int(extra)}":imp})
                    if temp in (319,324) and name=="conservative" and model=="HN":
                        for target in (1,3,4):
                            profile_rows(case,x,s,model,white,fit,profiles,starts,cfg,target=target)
                rows.append(result)

        if temp in (319,324):
            allowed=np.flatnonzero(conservative)
            testing=allowed[1::3]
            pool=np.setdiff1d(allowed,testing)
            for n in cfg["heldout_ppc_budgets"]:
                train=pool[np.round(np.linspace(0,len(pool)-1,n)).astype(int)]
                for model in ("HN","HN+DC"):
                    case=f"ppc-{temp}-heldout-{n}-{model}"
                    _,white=whitening(covariance(f[train],cfg["experimental_reference_sigma"],"iid"))
                    fit=fit_spectrum(f[train],y[train],model,white)
                    log_starts(starts,case,"fit",fit.starts)
                    row=dict(case_id=case,temperature_K=temp,budget=n,model=model,
                             train_hz=" ".join(map(str,f[train])),test_hz=" ".join(map(str,f[testing])),
                             success=np.isfinite(fit.cost))
                    if row["success"]:
                        residual=spectrum(f[testing],fit.params,model)-y[testing]
                        row.update(peak_hz=1/(2*np.pi*10.**fit.params[2]),
                                   heldout_rmse_real=np.sqrt(np.mean(residual.real**2)),
                                   heldout_rmse_loss=np.sqrt(np.mean(residual.imag**2)))
                    heldout.append(row)
    for name,table in (("ppc_parametric_stability",rows),("ppc_profiles",profiles),
                       ("ppc_optimizer_starts",starts),("ppc_heldout_diagnostic",heldout)):
        write_csv(out/f"{name}.csv",table)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage",required=True,choices=("pilot","confirmatory","ablation","ppc","coverage"))
    p.add_argument("--output",type=Path,default=Path("results/phase3"))
    a=p.parse_args()
    cfg=json.loads(CONFIG.read_text())
    out=a.output/a.stage
    out.mkdir(parents=True,exist_ok=True)
    started=perf_counter()
    if a.stage=="pilot":
        evaluate(primary_design(cfg,cfg["pilot_seed"],cfg["pilot_power"],"pilot"),out,cfg)
    elif a.stage=="confirmatory":
        for seed in cfg["confirmation_seeds"]:
            block=out/str(seed)
            block.mkdir(exist_ok=True)
            evaluate(primary_design(cfg,seed,cfg["confirmation_power"],"confirmatory"),block,cfg)
    elif a.stage=="ablation":
        evaluate(ablation_design(cfg),out,cfg)
    elif a.stage=="ppc":
        ppc_experiment(cfg,out)
    else:
        sampling_coverage(cfg,out)
    meta=dict(stage=a.stage,seconds=perf_counter()-started,
              peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              rss_units="bytes" if platform.system()=="Darwin" else "KiB",
              python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
              platform=platform.platform(),config_sha256=hashlib.sha256(CONFIG.read_bytes()).hexdigest(),
              git_base=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip())
    (out/"performance.json").write_text(json.dumps(meta,indent=2)+"\n")
    print(meta,flush=True)


if __name__=="__main__":
    main()

"""Summarize Phase 3 calculations, retain denominators and render reproducible figures."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from identifiability import ACTIVE, NAMES, SCALES, jacobian
from phase3_analysis import write_csv

ROOT=Path("results/phase3")
OUT=ROOT/"summary"


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def cases(folder):
    y={x["case_id"]:x for x in read(folder/"recovery.csv")}
    return [dict(**x,**{k:v for k,v in y[x["case_id"]].items() if k!="case_id"})
            for x in read(folder/"manifest.csv")]


def true(row,key):
    return row.get(key)=="True"


def numbers(rows,key):
    return np.array([float(r[key]) for r in rows if r.get(key) and np.isfinite(float(r[key]))])


def summarize(rows):
    n=len(rows)
    if not n:
        return dict(n=0,recovery_rate=np.nan)
    success=[r for r in rows if true(r,"success")]
    profiles=[r for r in rows if true(r,"profile_preselected")]
    valid_profiles=[r for r in profiles if r.get("profile_state") in ("open","closed")]
    accepted=[r for r in profiles if r["decision"] in ("identifiable","weak")]
    errors=numbers(success,"error_decades")
    absolute=np.abs(errors)
    latent_real=numbers(success,"rmse_latent_real")
    latent_loss=numbers(success,"rmse_latent_loss")
    successes=sum(true(r,"recovery_success") for r in rows)
    block_rates=[np.mean([true(r,"recovery_success") for r in rows if r["seed"]==s])
                 for s in sorted(set(r["seed"] for r in rows))]
    return dict(
        n=n,n_independent_systems=len({r["system_id"] for r in rows}),solved=len(success),recovered=successes,
        recovery_rate=successes/n,failure_rate=1-len(success)/n,
        block_rate_min=min(block_rates),block_rate_max=max(block_rates),
        median_signed_error=np.median(errors) if len(errors) else np.nan,
        median_absolute_error=np.median(absolute) if len(errors) else np.nan,
        p90_absolute_error=np.quantile(absolute,.9) if len(errors) else np.nan,
        median_latent_real_rmse=np.median(latent_real) if len(errors) else np.nan,
        median_latent_loss_rmse=np.median(latent_loss) if len(errors) else np.nan,
        profiles=len(profiles),valid_profiles=len(valid_profiles),
        open_profiles=sum(r.get("profile_state")=="open" for r in profiles),
        nominal_inclusion_valid=(np.mean([true(r,"nominal_truth_in_set") for r in valid_profiles])
                                 if valid_profiles else np.nan),
        accepted=len(accepted),identifiable=sum(r.get("decision")=="identifiable" for r in profiles),
        rejected=len(profiles)-len(accepted),
        accepted_accuracy=np.mean([true(r,"recovery_success") for r in accepted]) if accepted else np.nan,
        false_confident=sum(true(r,"false_confidence") for r in accepted),
        all_profile_recovery=np.mean([true(r,"recovery_success") for r in profiles]) if profiles else np.nan,
    )


def ordered_labels(rows,key):
    if key=="placement":
        return ["below","lower_boundary","near_lower","interior","near_upper","upper_boundary","above"]
    labels=sorted({r[key] for r in rows if r[key]})
    try:
        return sorted(labels,key=float)
    except ValueError:
        return labels


def reports(primary,ablation):
    out=[dict(axis="overall",level="all",**summarize(primary))]
    for key in ("placement","budget","band_decades","noise_sd","noise_mode","generating_model","spacing"):
        for label in ordered_labels(primary,key):
            out.append(dict(axis=key,level=label,**summarize([r for r in primary if r[key]==label])))
    write_csv(OUT/"primary_summary.csv",out)
    write_csv(OUT/"ablation_summary.csv",[
        dict(arm=label,**summarize([r for r in ablation if r["arm"]==label]))
        for label in ordered_labels(ablation,"arm")
    ])
    matched={(r["system_id"],r["draw"]):r for r in ablation if r["arm"]=="matched"}
    rng=np.random.default_rng(3366)
    paired=[]
    anchor={"omit_conductivity":"matched_conductive"}
    for arm in ordered_labels(ablation,"arm"):
        control=anchor.get(arm,"matched")
        reference=matched if control=="matched" else {
            (r["system_id"],r["draw"]):r for r in ablation if r["arm"]==control}
        effects={}
        joint_errors=[]
        compared=[r for r in ablation if r["arm"]==arm]
        for r in compared:
            b=reference[(r["system_id"],r["draw"])]
            effects.setdefault(r["system_id"],[]).append(int(true(r,"recovery_success"))-int(true(b,"recovery_success")))
            if true(r,"success") and true(b,"success"):
                joint_errors.append(float(r["abs_error_decades"])-float(b["abs_error_decades"]))
        effect=np.array([np.mean(v) for v in effects.values()])
        draws=rng.choice(effect,(1500,len(effect)),replace=True).mean(axis=1)
        lo,hi=np.quantile(draws,[.025,.975])
        paired.append(dict(arm=arm,comparator=control,systems=len(effect),paired_draws=len(compared),
                           change_recovery=effect.mean(),resample_low=lo,resample_high=hi,
                           pairs_with_both_fits=len(joint_errors),
                           median_change_absolute_error=np.median(joint_errors) if joint_errors else np.nan))
    write_csv(OUT/"ablation_paired.csv",paired)


def map_plot(primary):
    # Low-count cells retain their descriptive rates and sample sizes.
    h=[r for r in primary if r["generating_model"] in ("HN","HN+DC")]
    for r in h:
        r["alpha_group"]="α < 0.75" if float(r["alpha"])<.75 else "α ≥ 0.75"
        r["beta_group"]="β < 0.5" if float(r["beta"])<.5 else "β ≥ 0.5"
    c=[r for r in primary if r["generating_model"]=="HN+DC"]
    for r in c:
        r["sigma_group"]="σ < 10⁻¹¹" if float(r["sigma_s_m"])<1e-11 else "σ ≥ 10⁻¹¹"
        r["strength_group"]="Δε < 0.25" if float(r["log10_strength"])<np.log10(.25) else "Δε ≥ 0.25"
    panels=[
        (primary,"band_decades","noise_sd","Bandwidth and noise","Bandwidth (decades)","Noise scale ε″"),
        (primary,"budget","placement","Budget and peak position","Frequencies","Peak placement"),
        (h,"alpha_group","beta_group","HN broadening and asymmetry","Low-side shape","Asymmetry"),
        (c,"strength_group","sigma_group","Conductivity and strength","Strength","Conductivity (S/m)"),
    ]
    fig,axes=plt.subplots(2,2,figsize=(12,9),layout="constrained")
    records=[]
    for ax,(rows,xkey,ykey,title,xname,yname) in zip(axes.flat,panels,strict=True):
        xs,ys=ordered_labels(rows,xkey),ordered_labels(rows,ykey)
        rates=np.full((len(ys),len(xs)),np.nan)
        for i,y in enumerate(ys):
            for j,x in enumerate(xs):
                selected=[r for r in rows if r[xkey]==x and r[ykey]==y]
                stats=summarize(selected)
                records.append(dict(panel=title,x=x,y=y,**stats))
                if selected:
                    p=stats["recovery_rate"]
                    rates[i,j]=p
                    ax.text(j,i,f"{p:.0%}\nn={len(selected)}",ha="center",va="center",
                            color="white" if p<.55 else "black",fontsize=8)
        im=ax.imshow(rates,vmin=0,vmax=1,cmap="cividis",aspect="auto")
        ax.set(xticks=range(len(xs)),yticks=range(len(ys)),xticklabels=xs,yticklabels=ys,
               title=title,xlabel=xname,ylabel=yname)
        if ykey=="placement":
            ax.set_yticklabels([y.replace("_"," ") for y in ys])
    fig.colorbar(im,ax=axes,label="Recovery within 0.10 decade")
    fig.savefig(OUT/"recoverability_maps.png",dpi=200)
    plt.close(fig)
    write_csv(OUT/"recoverability_map_cells.csv",records)


def sensitivity_plot():
    f=np.geomspace(1,1e5,121)
    names=("ε∞","log₁₀ Δε","log₁₀ τpeak","α","β","log₁₀ σ")
    colors=("#277589","#ad602c","#a32a43","#398650","#6456a4","#707070")
    fig,axes=plt.subplots(2,3,figsize=(13,7),layout="constrained",sharex=True)
    values,peaks=[],[]
    for model,ax in zip(ACTIVE,axes.flat):
        p=np.array([2.4,-.45,-3.,.68,.47,-10.5])
        active=ACTIVE[model]
        for i in (3,4):
            if i not in active: p[i]=1
        j=jacobian(f,p,model)*SCALES[list(active)]
        n=len(f)
        for k,i in enumerate(active):
            a,b=j[:n,k],j[n:,k]
            ax.loglog(f,np.maximum(abs(a),1e-12),color=colors[i],label=names[i])
            ax.loglog(f,np.maximum(abs(b),1e-12),color=colors[i],linestyle=":")
            values.extend(dict(model=model,parameter=NAMES[i],frequency_hz=x,scaled_real=a1,scaled_loss=b1)
                          for x,a1,b1 in zip(f,a,b,strict=True))
            peaks.append(dict(model=model,parameter=NAMES[i],real_max_hz=f[np.argmax(abs(a))] if np.any(a) else "",
                              loss_max_hz=f[np.argmax(abs(b))] if np.any(b) else "",
                              real_max=np.max(abs(a)),loss_max=np.max(abs(b))))
        ax.set(title=model,ylim=(1e-6,3),ylabel="Absolute scaled sensitivity",xlabel="Frequency (Hz)")
        ax.grid(alpha=.2)
    handles,labels=axes.flat[4].get_legend_handles_labels()
    axes.flat[5].axis("off")
    axes.flat[5].legend(handles,labels,loc="center",title="Solid ε′ · dotted ε″")
    fig.savefig(OUT/"sensitivity_curves.png",dpi=180)
    plt.close(fig)
    write_csv(OUT/"sensitivity_values.csv",values)
    write_csv(OUT/"sensitivity_maxima.csv",peaks)


def local_summary(primary,blocks):
    manifest={r["case_id"]:r for r in primary}
    rows=[]
    for block in blocks:
        rows.extend(read(block/"local_information.csv"))
    output=[]
    for model in ACTIVE:
        for metric in sorted({r["matrix"] for r in rows}):
            a=[r for r in rows if r["matrix"]==metric and manifest[r["case_id"]]["generating_model"]==model]
            fractions=numbers(a,"information_fraction")
            conditions=numbers(a,"condition")
            correlations=[]
            for r in a:
                line=r.get("target_correlations","")
                if line: correlations.append([float(x) for x in line.split()])
            output.append(dict(
                model=model,matrix=metric,n=len(a),rank_deficient=sum(int(r["rank"])<len(ACTIVE[model]) for r in a),
                median_finite_condition=np.median(conditions) if len(conditions) else np.nan,
                median_info_fraction=np.median(fractions) if len(fractions) else np.nan,
                median_absolute_target_correlations=(" ".join(f"{v:.5g}" for v in np.median(abs(np.array(correlations)),axis=0))
                                                      if correlations else ""),
            ))
    write_csv(OUT/"local_information_summary.csv",output)
    points=[]
    for mode in sorted({r["noise_mode"] for r in primary}):
        a=[r for r in rows if r["matrix"]=="whitened" and manifest[r["case_id"]]["noise_mode"]==mode]
        finite=numbers(a,"crlb_target_sd")
        points.append(dict(noise_mode=mode,n=len(a),median_local_target_sd=np.median(finite),
                           median_nuisance_information_fraction=np.median(numbers(a,"information_fraction"))))
    write_csv(OUT/"noise_information_summary.csv",points)


def data_figures(primary,ablation,blocks):
    fig,axes=plt.subplots(2,2,figsize=(11,7.8),layout="constrained")
    profiles=[r for p in blocks for r in read(p/"profiles.csv")]
    interior=next((r for r in primary if r["placement"]=="interior" and r.get("profile_state")=="closed"),None)
    near_edge=next((r for r in primary if r["placement"]!="interior" and r.get("profile_state")=="open"),None)
    for example in (interior,near_edge):
        if example:
            series=[r for r in profiles if r["case_id"]==example["case_id"] and true(r,"success")]
            x=[float(r["fixed_value"])-float(example["log10_tau_peak"]) for r in series]
            y=numbers(series,"cost")
            axes[0,0].plot(x,np.minimum(y-y.min(),15),"o-",label=f"{example['placement']} ({example['case_id']})")
    axes[0,0].axhline(3.841459,linestyle=":",color="black")
    axes[0,0].set(xlabel="Proposed minus true log₁₀ τpeak",ylabel="Δ cost, capped at 15",title="Prespecified synthetic profile examples")
    axes[0,0].legend(fontsize=7)

    profiles=read(ROOT/"ppc/ppc_profiles.csv")
    for temp in (319,324):
        for model in ("HN","HN+DC"):
            key=f"ppc-{temp}-conservative-{model}"
            a=[r for r in profiles if r["case_id"]==key and r["target"]=="log10_tau_peak"
               and float(r["bounds_extra"])==2 and true(r,"success")]
            if a:
                y=numbers(a,"cost")
                axes[0,1].plot(numbers(a,"fixed_value"),np.minimum(y-y.min(),15),"o-",label=f"{temp} K {model}")
    axes[0,1].axhline(3.841459,color="black",linestyle=":")
    axes[0,1].set(xlabel="Proposed log₁₀(τpeak / s)",ylabel="Δ descriptive cost, capped at 15",title="PPC conservative-window profiles")
    axes[0,1].legend(fontsize=7)

    a=read(OUT/"ablation_summary.csv")
    axes[1,0].barh([r["arm"].replace("_"," ") for r in a],[float(r["recovery_rate"]) for r in a],color="#277589")
    axes[1,0].set(xlabel="Fraction with peak error ≤0.10 decade",title="Paired discrepancy experiments",xlim=(0,1))
    for arm,color in (("matched","#277589"),("fit_debye","#a32a43"),("second_relaxation","#ad602c")):
        a=[r for r in ablation if r["arm"]==arm and true(r,"success")]
        x=[np.hypot(float(r["rmse_latent_real"]),float(r["rmse_latent_loss"])) for r in a]
        axes[1,1].scatter(x,numbers(a,"abs_error_decades"),s=12,alpha=.65,label=arm.replace("_"," "),color=color)
    axes[1,1].set(xscale="log",xlabel="Latent spectrum RMSE (combined)",ylabel="Absolute peak-time error (decades)",
                  title="Spectral agreement and time recovery")
    axes[1,1].axhline(.10,color="black",linewidth=.8,linestyle=":")
    axes[1,1].legend(fontsize=7)
    fig.savefig(OUT/"profiles_and_discrepancy.png",dpi=200)
    plt.close(fig)


def covariance_window_plot():
    source=ROOT/"controls"/"paired_covariance_information.csv"
    if not source.exists():
        return
    matches={}
    for row in read(source):
        matches.setdefault(row["case_id"],{})[row["mode"]]=row
    fig,axes=plt.subplots(1,2,figsize=(12,4.5),layout="constrained")
    modes=("unequal_iid","ar06","ar085","cross_component")
    names=("Unequal iid","AR(1) 0.60","AR(1) 0.85","Cross-component")
    pairs=[[float(r[m]["crlb_target_sd"])/float(r["iid"]["crlb_target_sd"])
            for r in matches.values()] for m in modes]
    axes[0].boxplot(pairs,tick_labels=names,showfliers=True)
    axes[0].axhline(1,color=".4",linestyle=":")
    axes[0].set(ylabel="Target lower-bound SD divided by iid",title="Paired covariance control (64 systems)")
    axes[0].tick_params(axis="x",labelrotation=15)
    records=read(ROOT/"ppc"/"ppc_parametric_stability.csv")
    windows=("primary","primary_drop_flagged","conservative","full","full_drop_flagged")
    for t,color in ((319,"#26758c"),(324,"#a14b2e")):
        for model,ls in (("HN","-"),("HN+DC","--")):
            values={r["window"]:float(r["peak_hz"]) for r in records if r["temperature_K"]==str(t)
                    and r["model"]==model and r.get("peak_hz")}
            axes[1].plot(range(len(windows)),[values[w] for w in windows],"o",linestyle=ls,
                         label=f"{t} K {model}",color=color)
    axes[1].set(xticks=range(len(windows)),xticklabels=["Primary","Primary omit","Conservative","Full","Full omit"],
                yscale="log",ylabel="Fitted dipolar peak (Hz)",title="PPC frequency-window stability")
    axes[1].tick_params(axis="x",labelrotation=15)
    axes[1].legend(fontsize=8)
    for ax in axes:
        ax.grid(axis="y",alpha=.22)
    fig.savefig(OUT/"covariance_and_window.png",dpi=200)
    plt.close(fig)


if __name__=="__main__":
    OUT.mkdir(exist_ok=True,parents=True)
    blocks=sorted(p for p in (ROOT/"confirmatory").iterdir() if p.is_dir())
    primary=[r for p in blocks for r in cases(p)]
    ablation=cases(ROOT/"ablation")
    reports(primary,ablation)
    map_plot(primary)
    sensitivity_plot()
    local_summary(primary,blocks)
    data_figures(primary,ablation,blocks)
    covariance_window_plot()
    print(f"Summary covers {len(primary)} confirmatory and {len(ablation)} paired rows.")

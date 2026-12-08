"""Frozen synthetic designs, observation covariance and separate perturbations."""
import numpy as np
from scipy.stats import qmc

from identifiability import NAMES, spectrum

ABLATIONS = (
    "matched", "fit_debye", "fit_cole_cole", "matched_conductive", "omit_conductivity",
    "second_relaxation", "instrument_step", "calibration_bias", "isolated_outlier",
    "missing_band", "assume_iid", "noise_free",
)


def frequency_grid(center, band, n, spacing, rng):
    lo,hi=center-band/2,center+band/2
    log_grid=np.linspace(lo,hi,n)
    if spacing=="linear":
        return np.linspace(10**lo,10**hi,n)
    if spacing=="jittered_log":
        log_grid[1:-1] += rng.uniform(-.35,.35,n-2)*band/(n-1)
    return 10.**log_grid


def choose(values, u):
    return values[min(int(u*len(values)),len(values)-1)]


def system_parameters(u, band, placement, model, center):
    positions={
        "below":-(.2+u[0])/band,
        "lower_boundary":0.,
        "near_lower":.03+.17*u[0],
        "interior":.2+.6*u[0],
        "near_upper":.8+.17*u[0],
        "upper_boundary":1.,
        "above":1+(.2+u[0])/band,
    }
    position=positions[placement]
    log_peak_f=center+(position-.5)*band
    pars=np.array([
        1.8+1.4*u[1], np.log10(.05)+(np.log10(1.2)-np.log10(.05))*u[2],
        -np.log10(2*np.pi)-log_peak_f,
        .55+.44*u[3] if model in ("Cole-Cole","HN","HN+DC") else 1.,
        .22+.73*u[4] if model in ("Cole-Davidson","HN","HN+DC") else 1.,
        -13.+4*u[5],
    ])
    return pars,position


def covariance(f, level, mode):
    n=len(f)
    q=np.log10(f/f[0])/np.log10(f[-1]/f[0])
    factors=np.ones(2*n)
    if mode=="relative":
        # Fixed component scales from a declared nominal response, not estimated parameters.
        reference=spectrum(f,np.array([2.4,-.45,-3.,.7,.5,-12.]),"HN")
        factors=np.r_[reference.real/2.4,np.maximum(-reference.imag,.025)/.1]
    elif mode=="heteroscedastic":
        factors=np.r_[1.5-.8*q,.7+1.5*q]
    elif mode=="cross_component":
        factors=np.r_[np.full(n,2.),np.ones(n)]
    rho={"ar06":.60,"ar085":.85,"cross_component":.45}.get(mode,0.)
    index=np.arange(n)
    frequency_cov=rho**np.abs(index[:,None]-index)
    cross=.30 if mode=="cross_component" else 0.
    correlation=np.kron([[1.,cross],[cross,1.]],frequency_cov)
    sd=level*factors
    return correlation*np.outer(sd,sd)


def primary_design(config, seed, power, split):
    dims=13
    for index,u in enumerate(qmc.Sobol(dims,scramble=True,seed=seed).random_base2(power)):
        rn=np.random.SeedSequence([seed,index])
        grid_seed,noise_seed=rn.spawn(2)
        band=choose(config["bands_decades"],u[0])
        n=choose(config["frequency_budgets"],u[1])
        placement=choose(config["placements"],u[2])
        level=choose(config["noise_levels"],u[3])
        noise=choose(config["noise_modes"],u[4])
        spacing=choose(config["spacings"],u[5])
        model=choose(config["shapes"],u[6])
        center=config["band_log10_center"]
        params,position=system_parameters(u[7:],band,placement,model,center)
        f=frequency_grid(center,band,n,spacing,np.random.default_rng(grid_seed))
        details=dict(case_id=f"{split}-{seed}-{index}",system_id=f"{split}-{seed}-{index}",
                     split=split,seed=seed,system_index=index,draw=0,arm="primary",
                     band_decades=band,budget=n,spacing=spacing,placement=placement,
                     peak_position=position,noise_sd=level,noise_mode=noise,fit_covariance=noise,
                     generating_model=model,fit_model=model)
        yield details,f,params,noise_seed,index%config["profile_stride"]==0


def ablation_design(config):
    seed=config["ablation_seed"]
    rng=qmc.Sobol(6,scramble=True,seed=seed).random_base2(config["ablation_power"])
    for index,u in enumerate(rng):
        band=(3,5)[index%2]
        budget=(13,34)[index//2%2]
        center=config["band_log10_center"]
        params,position=system_parameters(u,band,"interior","HN",center)
        f=frequency_grid(center,band,budget,"log",None)
        for draw in range(config["ablation_noise_repeats"]):
            for arm in ABLATIONS:
                gen="HN+DC" if arm in ("matched_conductive","omit_conductivity") else "HN"
                fit={"fit_debye":"Debye","fit_cole_cole":"Cole-Cole",
                     "matched_conductive":"HN+DC"}.get(arm,"HN")
                mode="ar085"
                fmt=dict(case_id=f"ablation-{index}-{draw}-{arm}",system_id=f"ablation-{index}",
                         split="ablation",seed=seed,system_index=index,draw=draw,arm=arm,
                         band_decades=band,budget=budget,spacing="log",placement="interior",
                         peak_position=position,noise_sd=.002,noise_mode=mode,
                         fit_covariance="iid" if arm=="assume_iid" else mode,
                         generating_model=gen,fit_model=fit)
                yield fmt,f,params,np.random.SeedSequence([seed,index,draw]),(index<4 and draw==0)


def contributions(f, params, generating_model, arm):
    latent=spectrum(f,params,generating_model)
    discrepancy=np.zeros(len(f),dtype=complex)
    bias=np.zeros_like(discrepancy)
    if arm=="second_relaxation":
        second=params.copy()
        second[0]=0
        second[1]+=np.log10(.25)
        second[2]-=1.4
        second[3:5]=(.85,.7)
        discrepancy=spectrum(f,second,"HN")
    if arm=="instrument_step":
        bias=-1j*(.004*(f>=52916)+.002*(f>=203280)+.001*(f>=1530600))
    elif arm=="calibration_bias":
        bias=.008*latent.real - .003j*np.log10(f/f[0])
    elif arm=="isolated_outlier":
        bias[len(f)//2]=-.018j
    return latent,discrepancy,bias


def truth_record(params, model):
    values=dict(zip(NAMES,params,strict=True))
    values["sigma_s_m"]=10.**params[5] if model=="HN+DC" else 0.
    values["dipolar_peak_hz"]=1/(2*np.pi*10.**params[2])
    return values

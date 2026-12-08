"""Local derivatives, noise whitening and nuisance-aware profile costs."""
from dataclasses import dataclass

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import least_squares

from forward_models import EPSILON_0_F_M, peak_time_ratio, relative_permittivity

NAMES = ("epsilon_inf", "log10_strength", "log10_tau_peak", "alpha", "beta", "log10_sigma")
ACTIVE = {
    "Debye": (0, 1, 2),
    "Cole-Cole": (0, 1, 2, 3),
    "Cole-Davidson": (0, 1, 2, 4),
    "HN": (0, 1, 2, 3, 4),
    "HN+DC": (0, 1, 2, 3, 4, 5),
}
SCALES = np.array([.5, .75, 1., .25, .25, 1.])
LOG10 = np.log(10.)


def stack(z):
    """Order observations as all ε′ values followed by all positive-loss values."""
    return np.r_[z.real, -z.imag]


def spectrum(f, params, model):
    einf, log_de, log_peak, alpha, beta, log_sigma = params
    tau = 10.**log_peak / peak_time_ratio(alpha,beta)
    sigma = 10.**log_sigma if model == "HN+DC" else 0.
    return relative_permittivity(f, einf, 10.**log_de, tau, alpha=alpha, beta=beta, sigma_dc_s_m=sigma)


def log_ratio_derivatives(alpha, beta):
    c = np.pi * alpha / (2 * (1 + beta))
    d = beta * c
    log_sine_ratio = np.log(np.sin(d)) - np.log(np.sin(c))
    da = (d / np.tan(d) - c / np.tan(c) - log_sine_ratio) / alpha**2
    db = c * (1 / np.tan(d) + 1 / np.tan(c)) / ((1 + beta) * alpha)
    return da, db


def jacobian(f, params, model):
    _, log_de, log_peak, alpha, beta, log_sigma = params
    tau = 10.**log_peak / peak_time_ratio(alpha,beta)
    log_argument = np.log(2 * np.pi * f * tau) + 1j*np.pi/2
    z = np.exp(alpha * log_argument)
    h = np.log1p(z)
    response = 10.**log_de * np.exp(-beta*h)
    q = z/(1+z)
    da, db = log_ratio_derivatives(alpha,beta)
    loss_conduction = -1j * 10.**log_sigma/(2*np.pi*f*EPSILON_0_F_M)
    columns = (
        np.ones_like(f,dtype=complex),
        LOG10*response,
        -beta * alpha * LOG10 * q * response,
        -beta * q * (log_argument-alpha*da) * response,
        (-h+beta*q*alpha*db) * response,
        LOG10*loss_conduction,
    )
    return np.column_stack([stack(columns[i]) for i in ACTIVE[model]])


def finite_difference(f, params, model, step=1e-5):
    cols=[]
    for i in ACTIVE[model]:
        offset=np.zeros(6)
        offset[i]=step
        if i in (3,4) and params[i]+step>1:
            # One-sided second-order derivative at shape constraints.
            z=(3*spectrum(f,params,model)-4*spectrum(f,params-offset,model)
               +spectrum(f,params-2*offset,model))/(2*step)
        else:
            z=(spectrum(f,params+offset,model)-spectrum(f,params-offset,model))/(2*step)
        cols.append(stack(z))
    return np.column_stack(cols)


def whitening(covariance):
    lower = cholesky(covariance, lower=True)
    return lower, lambda values: solve_triangular(lower, values, lower=True, check_finite=False)


def svd_metrics(j, target):
    _, values, vh = np.linalg.svd(j, full_matrices=False)
    tolerance = np.finfo(float).eps * max(j.shape) * values[0]
    rank = int(np.count_nonzero(values > tolerance))
    cond = values[0]/values[-1] if rank == j.shape[1] else np.inf
    direction = vh[-1].copy() if j.shape[0]>=j.shape[1] else np.linalg.svd(j,full_matrices=True)[2][-1].copy()
    direction *= np.sign(direction[np.argmax(np.abs(direction))])
    d = j[:,target]
    nuisance = np.delete(j,target,axis=1)
    residual = d-nuisance@np.linalg.lstsq(nuisance,d,rcond=None)[0]
    marginal = residual @ residual
    conditional = d @ d
    return values, rank, cond, direction, marginal, conditional


def information(j, active):
    target=active.index(2)
    values, rank, cond, direction, marginal, conditional = svd_metrics(j,target)
    fisher=j.T@j
    correlation=""
    if rank==j.shape[1] and cond<1e8:
        _, sv, vh=np.linalg.svd(j,full_matrices=False)
        cov=(vh.T/sv**2)@vh
        scale=np.sqrt(np.diag(cov))
        correlation=" ".join(f"{v:.8g}" for v in (cov/np.outer(scale,scale))[target])
    return dict(
        singular_values=" ".join(f"{v:.9g}" for v in values), rank=rank, condition=cond,
        weak_direction=" ".join(f"{v:.8g}" for v in direction),
        fisher_eigenvalues=" ".join(f"{v:.9g}" for v in np.linalg.eigvalsh(fisher)),
        conditional_target_info=conditional,marginal_target_info=marginal,
        information_fraction=marginal/conditional if conditional else 0.,
        crlb_target_sd=(1/np.sqrt(marginal) if marginal>np.finfo(float).eps*conditional else np.inf),
        target_correlations=correlation,
    )


def bounds(f, extra=2.):
    band_time=-np.log10(2*np.pi*np.array([f[-1],f[0]]))
    lower=np.array([.5,-3.,band_time[0]-extra,.12,.1,-16.])
    upper=np.array([6.,1.,band_time[1]+extra,1.,1.,-5.])
    return lower,upper


@dataclass
class Fit:
    params: np.ndarray
    cost: float
    starts: list


def fit_spectrum(f, y, model, whiten, *, fixed=None, anchor=None, extra=2., max_nfev=160):
    active=ACTIVE[model]
    free=[i for i in active if fixed is None or i!=fixed[0]]
    lo,hi=bounds(f,extra)
    initial=np.array([2.4,-.5,np.mean([lo[2],hi[2]]),1.,1.,-11.])
    centers=-np.log10(2*np.pi*np.array([f[np.argmax(y.imag*-1)],np.sqrt(f[0]*f[-1])]))
    starts=[]
    for k, peak in enumerate(centers):
        p=initial.copy()
        p[2]=peak
        for i in (3,4):
            if i in active:
                p[i]=(.66,.9)[k]
        starts.append(p)
    if anchor is not None:
        starts[0]=anchor.copy()
    if fixed is not None:
        initial[fixed[0]]=fixed[1]
    positions=[active.index(i) for i in free]

    def unpack(x):
        p=initial.copy()
        p[free]=x
        return p

    obs=whiten(stack(y))

    def residual(x):
        return whiten(stack(spectrum(f,unpack(x),model)))-obs

    def derivative(x):
        return whiten(jacobian(f,unpack(x),model)[:,positions])

    records=[]
    best=None
    for k,p in enumerate(starts):
        try:
            result=least_squares(residual,np.clip(p[free],lo[free],hi[free]),jac=derivative,
                                 bounds=(lo[free], hi[free]),max_nfev=max_nfev,x_scale="jac",
                                 ftol=1e-8,xtol=1e-8,gtol=1e-8)
            success=result.success and np.isfinite(result.cost)
            records.append(dict(start=k,success=success,status=result.status,nfev=result.nfev,cost=2*result.cost,
                                message=result.message))
            if success and (best is None or result.cost<best.cost):
                best=result
        except (ValueError, FloatingPointError, OverflowError) as exc:
            records.append(dict(start=k,success=False,status=-99,nfev=0,cost="",message=str(exc)))
    if best is None:
        return Fit(np.full(6,np.nan),np.inf,records)
    return Fit(unpack(best.x),2*best.cost,records)


def profile_cost(f, y, model, whiten, fit, target=2, extra=2.):
    lo,hi=bounds(f,extra)
    shift=np.array([-2,-1.2,-.6,-.3,-.16,-.08,-.04,0,.04,.08,.16,.3,.6,1.2,2])
    if target in (3,4):
        shift=shift*.5
    center=fit.params[target]
    grid=np.unique(np.r_[lo[target],np.clip(center+shift,lo[target],hi[target]),hi[target]])
    results=[fit_spectrum(f,y,model,whiten,fixed=(target,value),anchor=fit.params,extra=extra)
             for value in grid]
    return grid,results


def profile_region(grid,costs,threshold=3.841459):
    """Approximate width of the component containing the global grid minimum."""
    if not np.isfinite(costs).all():
        return np.nan,np.nan,"failed",0
    delta=costs-costs.min()
    accepted=delta<=threshold
    changes=np.diff(np.r_[False,accepted,False].astype(int))
    starts=np.flatnonzero(changes==1)
    stops=np.flatnonzero(changes==-1)-1
    index=np.argmin(costs)
    lo,hi=next((i,j) for i,j in zip(starts,stops,strict=True) if i<=index<=j)
    left=grid[0] if lo==0 else np.interp(threshold,delta[[lo,lo-1]],grid[[lo,lo-1]])
    right=grid[-1] if hi==len(grid)-1 else np.interp(threshold,delta[[hi,hi+1]],grid[[hi,hi+1]])
    state="open" if lo==0 or hi==len(grid)-1 else "closed"
    return left,right,state,len(starts)

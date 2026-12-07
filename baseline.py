"""Synthetic Debye sanity check. No measured data or ML."""
import numpy as np
from scipy.optimize import least_squares
from pathlib import Path
import csv

from forward_models import relative_permittivity

def debye(f, p):
    high, strength, log_tau = p
    return relative_permittivity(f, high, strength, 10**log_tau)

def fit(f,y):
    def residual(p):
        r=debye(f,p)-y
        return np.r_[r.real,r.imag]
    return least_squares(residual,[2,2,-6],bounds=([1,0,-10],[10,15,-2]))

def run():
    rng=np.random.default_rng(42)
    grid=np.geomspace(1e2,1e8,241)
    Path('results').mkdir(exist_ok=True)
    with open('results/synthetic.csv','w',newline='') as out:
        w=csv.writer(out)
        w.writerow(['case','samples','abs_log10_tau_error','heldout_complex_rmse','success'])
        for case in range(50):
            p=rng.uniform([1.5,1,-7],[4,6,-5])
            clean=debye(grid,p)
            noisy=clean+0.03*(rng.normal(size=len(grid))+1j*rng.normal(size=len(grid)))
            for n in [5,13,49]:
                idx=np.linspace(0,len(grid)-1,n,dtype=int)
                test=np.delete(grid,idx)
                res=fit(grid[idx],noisy[idx])
                err=debye(test,res.x)-debye(test,p)
                w.writerow([case,n,abs(res.x[2]-p[2]),np.sqrt(np.mean(abs(err)**2)),res.success])
if __name__=='__main__': run()

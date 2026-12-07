"""Run from project root. No network required with packaged files."""
import hashlib, subprocess, sys, zipfile, io, csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from audit import audit
from baseline import run

def main():
    for file,digest in [('protocol.docx','b0021fb2a27d17675f033503f7b3fc62'),('zenodo.zip','e1bf1045faca4a1ed661b4ba0b6c4ec3')]:
        if hashlib.md5((Path('data')/file).read_bytes()).hexdigest()!=digest:
            raise ValueError('Check data/SOURCE.md for '+file)
    subprocess.run([sys.executable,'-m','unittest','-v'],check=True)
    audit()
    run()
    def rows(path):
        with open(path,newline='') as f:
            return list(csv.reader(f))
    if rows('results/inventory.csv')!=rows('reference/inventory.csv'):
        raise RuntimeError('Inventory changed')
    def errors(folder):
        data=rows(folder+'/synthetic.csv')[1:]
        if len(data)!=150 or any(r[-1]!='True' for r in data):
            raise RuntimeError('Check synthetic fit outcomes')
        return np.array([r[:4] for r in data],float)
    np.testing.assert_allclose(errors('results'),errors('reference'),rtol=1e-4,atol=1e-6)
    fig,axes=plt.subplots(2,4,figsize=(14,6),layout='constrained')
    with zipfile.ZipFile('data/zenodo.zip') as z:
        for j,key in enumerate(['pe','PMMA','pp','tpe']):
            name=next(n for n in z.namelist() if n.endswith('/point1_'+key+'.prn'))
            x=np.loadtxt(io.BytesIO(z.read(name)),skiprows=1)
            x=x[(x!=9999).all(1)&np.isfinite(x).all(1)&(x[:,0]>0)]
            axes[0,j].set_title(key.upper())
            for i in range(2):
                ax=axes[i,j]
                ax.semilogx(x[:,0],x[:,1+i],'.',ms=2,color=['#195494','#a34320'][i])
                ax.grid(alpha=.2)
                if i: ax.set_xlabel('Frequency (Hz)')
    axes[0,0].set_ylabel('Real permittivity')
    axes[1,0].set_ylabel('Loss as reported')
    fig.suptitle('Zenodo 15662398  |  Position 1 only  |  Independent vertical scales')
    fig.savefig('results/overview.png',dpi=160)
    print('Reference checks passed. Open results/overview.png.')
if __name__=='__main__': main()

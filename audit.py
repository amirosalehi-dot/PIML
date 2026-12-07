"""Fetch a fixed public archive, check its digest, and inventory spectra."""
from pathlib import Path
from urllib.request import urlretrieve
import hashlib, csv, zipfile, io
import numpy as np

URL = 'https://zenodo.org/records/15662398/files/FTPO_IEMN_Dielectric%20measurements%20-%20Polymers%20_0102024.zip?download=1'
def audit():
    path = Path('data/zenodo.zip')
    path.parent.mkdir(exist_ok=True)
    Path('results').mkdir(exist_ok=True)
    if not path.exists():
        urlretrieve(URL, path)
    if hashlib.md5(path.read_bytes()).hexdigest() != 'e1bf1045faca4a1ed661b4ba0b6c4ec3':
        raise ValueError('Archive differs from Zenodo v1. Inspect it before continuing.')
    with zipfile.ZipFile(path) as z, open('results/inventory.csv','w',newline='') as out:
        w=csv.writer(out)
        w.writerow(['file','rows','flagged_rows','negative_loss_unflagged','min_Hz','max_Hz'])
        for name in sorted(z.namelist()):
            if not name.endswith('.prn'): continue
            x=np.loadtxt(io.BytesIO(z.read(name)),skiprows=1)
            ok=np.isfinite(x).all(axis=1)&(x[:,0]>0)&(x!=9999).all(axis=1)
            f=x[ok,0]
            w.writerow([Path(name).name,len(x),sum(~ok),sum(x[ok,2]<0),min(f,default=''),max(f,default='')])
if __name__=='__main__': audit()

"""Within nominal 100-column groups. Descriptive row bootstrap."""
import csv,sys,h5py,numpy as np
rng=np.random.default_rng(5604)
from pathlib import Path
import hashlib
expected=Path(__file__).with_name('raw.sha256').read_text().splitlines()
if len(sys.argv)!=3:raise SystemExit("Provide Gaussian then three-peak DTU v1 files.")
for path,line in zip(sys.argv[1:],expected):
 digest=hashlib.sha256()
 with open(path,'rb') as inp:
  for chunk in iter(lambda:inp.read(1048576),b''):digest.update(chunk)
 if digest.hexdigest()!=line.split()[0]:raise SystemExit("DTU file or order mismatch: "+path)
with open("blocks.csv","w") as f:
 w=csv.writer(f)
 w.writerow("file m variable ratio p025 p975".split())
 for index,path in enumerate(sys.argv[1:3]):
  with h5py.File(path) as raw:
   x,p,y=[raw[k][:].astype(float) for k in ("Targeted_Displacement_X","Targeted_Displacement_P","Calculated_Displacement_X")]
  assert x.shape==(100,10000)
  if index==0:
   a=np.linalg.lstsq(np.c_[x[:50].ravel(),p[:50].ravel(),np.ones(500000)],y[:50].ravel(),rcond=None)[0]
  rows=rng.integers(0,50,(2000,50))
  for m in (2,4,16,100):
   for name,data in [('target',x),('residual',y-a[0]*x-a[1]*p-a[2])]:
    z=data[50:].reshape(50,100,100)[:,:,:100//m*m].reshape(50,-1,m)
    def var(q):
     u=q.reshape(50,-1)
     j=u.mean(1); k=(u*u).mean(1)
     return np.r_[k.mean()-j.mean()**2,k[rows].mean(1)-j[rows].mean(1)**2]
    b=var(z)/var(z.mean(2))
    w.writerow([("Gaussian","Three-peak")[index],m,name,b[0],*np.quantile(b[1:],[.025,.975])])

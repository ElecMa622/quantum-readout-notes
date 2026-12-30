import numpy as np,csv
from scipy.special import roots_hermitenorm,ndtri,ndtr
from math import ceil,log,log1p,sqrt,exp,sin,radians
def save(file,header,rows):
 with open(file+'.csv','w') as f:
  w=csv.writer(f);w.writerow(header.split());w.writerows(rows)
nodes={}
for n in (128,256):
 x,p=roots_hermitenorm(n);nodes[n]=x,p/p.sum()
def calc(b,v):
 n={(2.5,0):375,(2.5,8.54):22,(3.5,8.54):188,(4.5,8.54):3324,(4.5,7.69):8466}[b,round(-10*log(v)/log(10),2)]
 return None,None,n,.8*exp(-2*b*b*v/(1+4*v)),2*b/(1+4*v),None
rng=np.random.default_rng(5602);out=[]
for b,db in [(2.5,0),(2.5,8.54),(3.5,8.54),(4.5,8.54),(4.5,7.69)]:
 v=10**(-db/10);low,high,n,h,k,_=calc(b,v);R=3000
 for H in [0,1]:
  hits=0
  for j in range(0,R,50):
   x=rng.normal(0,.5,(50,n))
   if H:
    bad=rng.random(x.shape)*1.8>1+.8*np.sin(2*b*x)
    while bad.any():
     a=rng.normal(0,.5,bad.sum());x[bad]=a;bad[bad]=rng.random(len(a))*1.8>1+.8*np.sin(2*b*a)
   y=x+rng.normal(0,sqrt(v),x.shape)
   hits+=np.sum((np.log1p(h*np.sin(k*y)).sum(1)>0)==H)
  out.append([b,db,n,H,R,hits,hits/R])
save('check','beta dB N H trials correct fraction',out)

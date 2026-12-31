# Johnson eigenvalues via polynomial coefficients.
from math import comb as C
from fractions import Fraction as F
from functools import lru_cache
import csv
@lru_cache(None)
def pol(a,j):
 # (1-z)^j times sum C(a-j,h)^2 z^h
 return [sum((-1)**q*C(j,q)*C(a-j,s-q)**2 for q in range(max(0,s-a+j),min(s,j)+1)) for s in range(a+1)]
def run(k):
 H=k//2+int(k%4==1)
 b,z={0:(F(1),F(1)),1:(F(2),F(H,H+1)),2:(F(1),F(1)),3:(F(2,H+2),F(H+2,H+1))}[k%4]
 Z=z*C(k,H)+C(k,H-1)
 # normalize eigenvalues by 2^k
 target=1/Z
 def val(a,j,h):
  if h>a:return F(0)
  return F(2**h,C(k,a)*C(k,h))*sum(F(x*C(a-s,h),C(a,s)) for s,x in enumerate(pol(a,j)))
 lo=min((b*val(a,j,0)+k*val(a,j,1))/(k+b) for a in range(k+1) for j in range(a+1))
 hi=max((z*C(k,H)*val(H,H,h)+C(k,H-1)*val(H-1,H-1,h))/Z for h in range(k+1))
 assert target==lo==hi
 return k,k/(k+b),Z*2**k,float(Z*2**k/C(2*k,k))
with open('certificate.csv','w') as f:
 w=csv.writer(f);w.writerow('k weight_kminus1 kappa2 ratio_to_d'.split())
 for k in range(1,51):w.writerow(run(k))

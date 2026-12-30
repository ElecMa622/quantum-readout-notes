import numpy as np
from scipy.special import roots_hermitenorm,ndtri
from scipy.fft import rfft,irfft,next_fast_len
from math import ceil,log,log1p
def calc(v,N,b=4.5):
 a=b/np.sqrt(1+4*v);h=.8*np.exp(-2*b*b*v/(1+4*v))
 if N:
  x,p=nodes[N];d=h*np.sin(x*a)
 else:
  t=np.arange(4096)*np.pi/2048;d=h*np.sin(t)
  p=(1+sum(2*np.exp(-.5*(j*a)**2)*np.cos(j*t) for j in range(1,24)))/len(t)
 q=np.log1p(d);u=p@q;gap=p@(q*d)
 lr=log1p(-.5*(p@(d/(1+np.sqrt(1+d)))**2))
 sd=np.sqrt(p@(q-u)**2)+np.sqrt((p*(1+d))@(q-u-gap)**2)
 return lr,ceil(log(8/9)/(2*lr)),ceil(log(2/3)/lr),ceil((ndtri(2/3)*sd/gap)**2)
nodes={}
for n in (128,256):
 x,p=roots_hermitenorm(n);nodes[n]=x,p/p.sum()
vs=10**(-.854)
for v in [1,vs]:
 for N in [128,256,0]:
  z=[calc(v/m,N) for m in range(1,129)]
  print(v,N,z[0],*[min((a[i]*m,m) for m,a in enumerate(z,1)) for i in range(1,4)])
 for m in ([75,128] if v==1 else [13,128]):
  a,b,c=[calc(v/m,j)[0] for j in [128,256,0]]
  print(m,a,b,c,abs(a/b-1),abs(b/c-1))
def success(v,m,n,B):
 # Exact bin masses up to wrapped-normal Fourier truncation. Round each log likelihood within half a bin.
 a=4.5/np.sqrt(1+4*v/m);h=.8*np.exp(-40.5*v/(m+4*v))
 edges=np.linspace(np.log1p(-h),np.log1p(h),B+1)
 t=np.arcsin(np.clip(np.expm1(edges)/h,-1,1));t[0]=-np.pi/2;t[-1]=np.pi/2
 cdf=.5+(t+sum(np.exp(-2*(a*j)**2)*np.sin(2*j*t)/j for j in range(1,9)))/np.pi
 prob=np.diff(cdf);size=next_fast_len(B*n)
 pp=irfft(rfft(prob,size)**n,size)
 dx=(edges[-1]-edges[0])/B
 mid=n*edges[0]+dx*(np.arange(size)+n/2)
 return [1-.5*pp@np.exp(np.minimum(mid+offset*dx*n,0)) for offset in [.5,0,-.5]]
for v,m,n in [(1,75,6),(vs,13,5),(1,74,6),(vs,12,5),(1,89,5),(vs,10,6),(vs,9,7),(1,64,7)]:
 print(v,m,n,success(v,m,n,65536))
for v,C in [(1,450),(vs,65)]:
 print('candidates',[(m,(C-1)//m) for m in range(1,129) if calc(v/m,0)[1]*m<C][::10])
import csv
with open('audit.csv','w') as file:
 w=csv.writer(file);w.writerow(['probe','m','n','cost','lower_success','central','upper_success','method'])
 for probe,v,C in [('vac',1,445),('sq',vs,65)]:
  results=[]
  for m in range(1,min(C,129)):
   n=(C-1)//m
   lr=calc(v/m,0)[0];up=.5*(1+np.sqrt(-np.expm1(2*n*lr)))
   if up<.66:out=[.5,'',up,'affinity']
   else:out=success(v,m,n,16384)+['fft']
   results.append((out[2],m,n));w.writerow([probe,m,n,m*n,*out])
  print(probe,sorted(results,reverse=True)[:5])
  m=C//5;ans=success(v,m,5,131072);print(ans);w.writerow([probe,m,5,C,*ans,'fft'])
  assert max(results)[0]<2/3<ans[0]
for b in (2.5,3.5,4.5):
 print('GH maximum',b,max((abs(calc(v/m,128,b)[0]/calc(v/m,256,b)[0]-1),v,m) for v in [vs,1] for m in range(1,129)))
with open('design.csv','w') as f:
 w=csv.writer(f);w.writerow(['beta','dB','cap','lower','upper','plan','m_plan'])
 for b in (2.5,3.5,4.5):
  for s in (0,7.69,8.54):
   for M in ([1,2,4,8,16,32,64,128] if b==4.5 else [1]):
    d=[calc(10**(-s/10)/m,0,b) for m in range(1,M+1)]
    lo,hi,pl=[min((z[i]*m,m) for m,z in enumerate(d,1)) for i in (1,2,3)]
    w.writerow([b,s,M,lo[0],hi[0],*pl])
with open('sensitivity.csv','w') as f:
 w=csv.writer(f);w.writerow(['eta','degrees','added','v','lower','upper','plan','ratio_lower'])
 for eta,deg,extra in [(1,0,0),(.9,1,.02),(.8,3,.05),(.6,5,.1),(.5,8,.1),(.5,12,.1)]:
  r=10**(-.854);u=np.sin(np.deg2rad(deg))**2
  v=1-eta+eta*(r*(1-u)+u*10**1.2)+extra
  z=calc(v,0)
  w.writerow([eta,deg,extra,v,*z[1:],calc(1+extra,0)[1]/z[2]])

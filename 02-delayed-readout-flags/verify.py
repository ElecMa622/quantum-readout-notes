"""Standalone review check, standard library only. Does not modify source papers."""
from math import sqrt,hypot
from random import Random
from statistics import NormalDist
from itertools import product
m=sqrt(.5);tc=(3-2*sqrt(2))/(7-4*sqrt(2))
print('t*',tc)
for t in (0,.1,tc,.4,.5):
 e=(1-t)/(2-3*t)
 print('t, eta0, feasible at m',t,e,e<=m)
print('table 2')
for i,j in product(range(3),repeat=2):
 A=[1,11/25,0];D=[0,14/25,20/25]
 a,b,c,d=.8*A[i],.2*D[j],.2*A[j],.8*D[i]
 B=hypot(a,b)+hypot(c,d) if a*c<=b*d else hypot(a+d,b+c)
 print(i,j,125*B,50*(1+B))
p1=(1+hypot(.6,.4))/2;p0=(1+m)/2
for power in [.5,.8,.9]:
 print('power, n per arm',power,(3+NormalDist().inv_cdf(power))**2*(p1*(1-p1)+p0*(1-p0))/(p1-p0)**2)
# Check arbitrary fixed classical channels without sorting. Enumerate all binary action maps.
def value(p,x,y,e):
 q=1-p;best=hypot(p,q);choices=[]
 for mask in product((0,1),repeat=len(x)):
    A=sum((1-k)*(e*a+(1-e)*b) for k,a,b in zip(mask,x,y))
    D=e*sum(k*a for k,a in zip(mask,x))
    choices.append((A,D))
 for (a,d),(c,b) in product(choices,repeat=2):
    if a*c<=b*d:best=max(best,hypot(p*a,q*b)+hypot(q*c,p*d))
 return best
rng=Random(5607)
def law(n):
 x=[rng.random() for _ in range(n)];return [z/sum(x) for z in x]
worst=0
for k in range(120):
 n=k%4+1;p=rng.uniform(.05,.95);x,y=law(n),law(n);M=hypot(p,1-p)
 peak=value(p,x,y,M)-M
 for j in range(51):
    e=j/50
    gap=value(p,x,y,e)-max(M,e)
    worst=max(worst,gap-peak*min(e/M,(1-e)/(1-M)))
print('120 fixed flag laws x 51 grid points: max chord bound violation',worst)
assert worst<1e-12
for k in range(501):
 t=k/1000
 assert (value(.5,[1-t,t],[t,1-t],m)>m+1e-10)==(t<tc)
print('binary symmetric spot checks passed')

def cutoff_value(p,x,y,e,common=False):
    order=sorted(range(len(x)),key=lambda i:x[i]/y[i] if y[i] else float('inf'),reverse=True)
    q=1-p
    choices=[(1.,0.)]
    X=Y=0.
    for i in order:
        X+=x[i];Y+=y[i]
        choices.append((max(0,1-e*X-(1-e)*Y),e*X))
    best=hypot(p,q)
    for i,(A,D) in enumerate(choices):
        for j,(C,E) in enumerate(choices):
            if common and i!=j:continue
            if A*C<=D*E:
                best=max(best,hypot(p*A,q*E)+hypot(q*C,p*D))
    return best

def cumulative(x,y):
    X=Y=0.
    for i in sorted(range(len(x)),key=lambda i:x[i]/y[i] if y[i] else float('inf'),reverse=True):
        X+=x[i];Y+=y[i]
        if X>m and Y<(1-m*X-m*sqrt(max(0,1-X**2)))/(1-m)-1e-12:return True
    return False
hits=0
for k in range(1000):
    n=2+k%4
    x,y=law(n),law(n)
    if k%10==0:y=[0]+law(n-1)
    p=rng.uniform(.01,.99);e=rng.random()
    assert abs(cutoff_value(p,x,y,e)-value(p,x,y,e))<1e-12
    assert abs(cutoff_value(.5,x,y,e,True)-value(.5,x,y,e))<1e-12
    assert cumulative(x,y)==(value(.5,x,y,m)>m+1e-12)
    hits+=int(cumulative(x,y))
print('1000 cumulative, equal-prior and double-prefix checks passed. Positive tests:',hits)
for i in range(201):
    t=tc*(i/200)**2
    a,b=1-t,1-2*t
    e=(a*b+sqrt(max(0,(a*b)**2-(a*a+b*b)*(a*a-.5))))/(a*a+b*b)
    assert abs(hypot(a-b*e,a*e)-m)<1e-12 and e>=a/(2-3*t)-1e-12
    assert abs(value(.5,[a,t],[t,a],e)-m)<1e-12
print('201 points on the rising boundary checked')

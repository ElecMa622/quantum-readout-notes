import numpy as np,csv
from scipy.linalg import expm
from scipy.optimize import brentq
from pathlib import Path
X=np.eye(2)[::-1];Z=np.diag([1.,-1]);I=np.eye(2)
def sig(s,v=1):
    return [(I+v*(s*Z+i*np.sqrt(1-s*s)*X))/2 for i in [1,-1]]
def thermal(r,n,N):
    a=np.diag(np.sqrt(np.arange(1,N)),1)
    d=expm(np.sqrt(-np.log(r)/2)*(a.T-a))
    p=(n/(1+n))**np.arange(N)
    return [u@np.diag(p/p.sum())@u.T for u in (d,d.T)]
def norm(M):return np.linalg.svd(M,compute_uv=False).sum()
def run(g,d,r=.8,s=.8,q=.5,states=None):
    U,V=sig(r) if states is None else states
    S=q*U+(1-q)*V
    T=d*S+g*(q*U-(1-q)*V)
    t=np.sqrt(1-s*s)
    D=(np.kron(T,I+s*Z)+np.kron(S,t*X))/2
    J=(1+abs(np.linalg.eigvalsh(D)).sum())/2
    L=(1+norm(t*S+1j*s*T))/2
    assert J>=L-1e-11
    return J,L,D
def gap(g,d,r=.8,s=.8):
    J,L,_=run(g,d,r,s)
    return J-L
def coeff(g,r=.8,s=.8):
    J,L,D=run(g,0,r,s)
    V=run(g,.1,r,s)[2]-D
    w,U=np.linalg.eigh(D)
    M=U.T@(10*V)@U
    jc=sum(abs(M[i,j])**2/(w[j]-w[i]) for i in [0,1] for j in [2,3])
    lc=s*s*(1-(1-r*r)*s*s*g*g/(1-s*s+s*s*g*g))/(4*(2*L-1))
    return jc-lc
def write(name,keys,rows):
    with open(name+'.csv','w') as f:
        w=csv.writer(f);w.writerow(keys.split());w.writerows(rows)
def loss(g,d,r=.8,s=.8):
    J,L,_=run(g,d,r,s)
    R=run(0,d,r,s)[0]
    if J-L<1e-13:return [J,L,J-L,1,1,0]
    eta=brentq(lambda x:run(g,d,r**x,s)[0]-L,0,1,xtol=2e-14)
    dep=brentq(lambda x:run(g,d,r,s,states=sig(r,x))[0]-L,0,1)
    return [J,L,J-L,eta,(L-R)/(J-R),1-dep]
for a,b,q,r,s,_,lo,hi,*rest in np.loadtxt('old_bounds.csv',delimiter=',',skiprows=1):
    J,L,_=run(a-b,a+b-1,r,s,q)
    assert lo-1e-10<=L<=hi+1e-10
print('7 previous brackets passed')
rows=[]
for g in (.2,.6,.9):
    for d in (.001,.005,.02,.05,.09,.2,.3):
        if g+d>=1:continue
        rows.append([g,d,coeff(g),gap(g,d)/d**2,*loss(g,d)])
write('loss','g delta coefficient ratio joint local gap eta_power eta_erasure depolarization_max',rows)
rows=[]
for g,d in [(.6,.2),(.6,.3),(.6,0)]:
    for n in (0,.001,.01,.05,.1,.2):
        J,L,_=run(g,d,states=thermal(.8,n,26))
        J0,L0,_=run(g,d,states=thermal(.8,n,18))
        M=run(g,d,states=sig(.8,1-n))
        # phase damping of FIRST signal only in the symmetric qubit basis
        U,V=sig(.8)
        P=run(g,d,states=[(1-n/2)*A+n/2*Z@A@Z for A in [U,V]])
        rows.append([g,d,n,J,L,J-L,max(abs(J-J0),abs(L-L0)),M[0]-M[1],M[0]-run(g,d)[1],P[0]-run(g,d)[1]])
write('noise','g delta level thermal_J thermal_L thermal_gap cutoff_change mixed_gap depol_vs_clean dephase_vs_clean',rows)
rows=[]
for T in (55,68,81):
    for tau in (1.1,5,10):
        g=np.exp(-tau/T)
        for pop in (.01,.1):
            d=(2*pop-1)*(1-g)
            for r in (.1,.5,.8,.95):
                rows.append([T,tau,pop,r,g,d,*loss(g,d,r,r)])
write('hardware','T_us wait_us equilibrium overlap g delta joint local gap eta_power eta_erasure depolarization_max',rows)
# condition on each sampled prefix and use the final symmetric Helstrom update
rng=np.random.default_rng(57)
err=[]
for n in range(2,7):
 for i in range(15):
    q=rng.uniform(.1,.9);U,V=sig(rng.uniform(.1,.9));A,B=q*U,(1-q)*V
    h=norm(A-B)
    for j in range(1,n):
        p,s=rng.uniform(.05,.95,2);U,V=sig(s)
        A,B=np.kron((1-p)*A+p*B,U),np.kron(p*A+(1-p)*B,V)
        h=np.sqrt(1-s*s+((1-2*p)*s*h)**2)
    err.append(abs(norm(A-B)-h))
print('symmetric chain',len(err),max(err))
assert max(err)<1e-12
from scipy.linalg import solve_sylvester
def cutoff(S,T,s):
    R=solve_sylvester(S,S,2*T)
    return norm(S@R@R-R@R@S)
def chain(steps):
    U,V=sig(.8); A,B=.5*U,.5*V
    for g,d in steps:
        S=A+B;T=g*(A-B)+d*S
        A,B=np.kron((S+T)/2,U),np.kron((S-T)/2,V)
    return [(1+norm(A-B))/2,(1+norm(.6*S+.8j*T))/2,cutoff(S,T,.8)]
rows=[]
for steps in [[(.6,0),(.6,0)],[(.6,.2),(.6,0)],[(.6,0),(.6,.2)],[(.6,.2),(0,.3),(.6,0)],[(.6,.2),(.5,0),(.6,0)]]:
    rows.append([str(steps),*chain(steps)])
write('chain','steps joint prefix_then_last commutator',rows)
print(rows)
out=[]
for tau in (1.1,10):
    g=np.exp(-tau/68);d=-.98*(1-g)
    for e in (.955,.974,.9941,.997,1):
        out.append([tau,e,run(g,d,.8**e)[0]-run(g,d)[1]])
write('crosscheck','wait_us eta gap',out)
print(out)

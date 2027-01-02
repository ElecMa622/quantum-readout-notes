import numpy as np
from scipy.linalg import solve_sylvester
rng=np.random.default_rng(457)
def rt(A):
 w,U=np.linalg.eigh(A)
 assert min(w)>0
 return (U*np.sqrt(w))@U.conj().T
same=[];other=[]
for n in (2,3,4,7):
 for i in range(90):
    U=np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
    V=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    S=np.eye(n)+V@V.conj().T/(3*n);S/=S.trace()
    r=np.where(np.arange(n)%2==0,.4,-.4) if i%2==0 else np.linspace(-.35,.55,n)
    R=(U*r)@U.conj().T
    T=(S@R+R@S)/2
    A=S+T;B=S-T
    L=solve_sylvester(S,S,2*T)
    assert np.linalg.norm(R-L)<1e-12
    M=(U*np.sqrt((1-r)/(1+r)))@U.conj().T
    fc=np.linalg.svd(rt(A)@rt(B),compute_uv=False).sum()
    fp=np.diag(U.conj().T@S@U).real@np.sqrt(1-r*r)
    res=[np.linalg.norm(S@R@R-R@R@S),np.linalg.norm(M@A@M-B),abs(fp-fc)]
    (same if i%2==0 else other).append(res)
print('compatible: max residuals',np.max(same,axis=0))
print('incompatible: min residuals',np.min(other,axis=0))
assert np.max(same)<1e-12 and np.min(other)>1e-12

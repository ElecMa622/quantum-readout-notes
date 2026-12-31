import numpy as np
from scipy.linalg import solve_sylvester
from audit_D import score,I,X,Z
norm=lambda A: np.linalg.svd(A,compute_uv=False).sum()
S=np.diag([.9,.1])
T=.18*X
R=solve_sylvester(S,S,2*T)
assert np.allclose(R,.36*X)
U=np.array([[1,1],[1,-1]])/np.sqrt(2)
for p in [.5,.7]:
    A=(2*p-1)*S+T
    print('prior, trace norm before and after X',p,norm(A),abs(np.diag(U.T@A@U)).sum())
assert abs(norm(A)-np.hypot(.32,.36))<1e-12
assert abs(abs(np.diag(U.T@A@U)).sum()-.4)<1e-12
D=.5*(np.kron(T,I+.8*Z)+np.kron(S,.3*X))
e,V=np.linalg.eigh(D)
H=(2*np.kron(Z,X)+3*np.kron(X,I))/np.sqrt(13)
assert np.max(abs(H-(V*np.sign(e))@V.T))<1e-12
for x,y in [(.6,-.6),(.8,.6),(.3,-.1)]:
    J,lo,hi=score(.5,.8,x,y,.3,0,.8,8192)
    print('biases, joint, sequential interval',x,y,J,lo,hi)
    if x==.6:assert J-hi>1e-5
    if x==.8:assert abs(J-.85)<1e-12 and abs(lo-.85)<1e-8
    if x==.3:assert lo-1e-9<=(1+norm(.3*S+.8j*(.1*S+.06*X)))/2<=hi+1e-9
F=(np.sqrt(.96)+.6)/2
print('distance squared plus fidelity squared',.25+F*F)
assert .25+F*F<1
rng=np.random.default_rng(421)
P=(I+.4*X+.6*Z)/2
M=(I-.2*X+.6*Z)/2
for q in [.5,5/9,.62]:
    d=q*np.kron(P,P)-(1-q)*np.kron(M,M)
    l,v=np.linalg.eigh(d)
    inertia=((l>1e-10).sum(),(l< -1e-10).sum())
    print('two copies, prior, inertia',q,tuple(map(int,inertia)))
    if q==5/9:assert inertia==(1,1)
    else:
        assert min(inertia)==1 and sum(inertia)==4
        assert abs(np.linalg.det(v[:,0 if inertia[1]==1 else -1].reshape(2,2)))>1e-7

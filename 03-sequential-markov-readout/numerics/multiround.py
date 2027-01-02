from audit_D import *
from itertools import product
def paths(q,P):
 for path in product(range(2),repeat=len(P)+1):
    yield path, [q,1-q][path[0]]*np.prod([p[i,j] for p,i,j in zip(P,path,path[1:])])
def diff(q,P,emit):
 D=0
 for path,p in paths(q,P):
    K=np.ones((1,1))
    for e,j in zip(emit,path):K=np.kron(K,e[j])
    D=D+p*(1-2*path[-1])*K
 return D
def mat(a,b):return np.array([[a,1-a],[b,1-b]])
def transformed(q,P,h,b,c):
 l,u=roots(h,b,c)
 z=2*P[-1][:,0]-1
 assert max(z)<u+1e-10 and min(z)>l-1e-10
 w=((u+l)*z-2*u*l)/(u-l)
 Q=[mat(*((1+z/w)/2))]
 for M in P[-2::-1]:
    a=M@w
    Q.insert(0,M*w[None,:]/a[:,None]);w=a
 C=np.dot([q,1-q],w)
 return q*w[0]/C,Q,[L(u,h,b,c)/(2*u),L(l,h,b,c)/(2*l)],C
def bound(D,N=4096):
 # measure only the first pulse immediately, permit joint access to all later ones
 n=len(D)//2;A=D[:n,:n];B=D[n:,n:];K=D[n:,:n]+D[:n,n:]
 def grid(r,t):
    theta=2*np.pi*(np.arange(N)+t)/N
    W=np.stack([np.ones(N),r*np.cos(theta),r*np.sin(theta)])
    V=sum(a[:,None,None]*M for a,M in zip(W,[A+B,A-B,K]))/2
    return W,abs(np.linalg.eigvalsh(V)).sum(axis=1)
 W,v=grid(1,0);p=linprog(-v,A_eq=W,b_eq=[1,0,0],options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
 assert p.success
 U,d=grid(1/np.cos(np.pi/N),.5);z=-p.eqlin.marginals
 return .5+z[0]+max(0,max(d-z@U))
rng=np.random.default_rng(415)
err=[];rows=[]
for n in range(2,7):
 for j in range(24):
    q=rng.uniform(.15,.85)
    h,b,c=.3,rng.uniform(-.18,.18),.6
    l,u=roots(h,b,c)
    P=[mat(*rng.uniform(.1,.9,2)) for _ in range(n-2)]
    z=np.array([u,l]) if j%2 else rng.uniform(l,u,2)
    P.append(mat(*((z+1)/2)))
    Q0,Q,F,C=transformed(q,P,h,b,c)
    base=[sig(r) for r in rng.uniform(.25,.9,n-1)]
    D=diff(q,P,base+[[L(1,h,b,c)/2,-L(-1,h,b,c)/2]])
    Dt=C*diff(Q0,Q,base+[F])
    err.append(np.linalg.norm(D-Dt,'fro'))
print('operator identity checks',len(err),max(err))
assert max(err)<1e-12
for x,y in [(.2,-3/17),(3/7,-1/3)]:
 for a,b2 in [(.8,.2),(60/77,15/83),(.5,.5),(.9,.35)]:
    P=[mat(a,b2),mat((1+x)/2,(1+y)/2)]
    Q0,Q,F,C=transformed(.5,P,.3,.1,.6)
    D=diff(.5,P,[sig(.8),sig(.8),[L(1,.3,.1,.6)/2,-L(-1,.3,.1,.6)/2]])
    joint=(1+abs(np.linalg.eigvalsh(D)).sum())/2
    upper=bound(D,8192)
    rows.append([x,y,a,b2,*Q[0][:,0],joint,upper,joint-upper])
write('three_round','x y a2 b2 tilted_a2 tilted_b2 joint first_cut_upper gap_lower',rows)

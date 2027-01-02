"""Independent tests of the 60K extension. Run with assertions enabled."""
import itertools as it,math,csv
from fractions import Fraction as F
import numpy as np
rng=np.random.default_rng(601121)
def partitions(n):
 if n==0:
  yield ();return
 for p in partitions(n-1):
  yield p+((n-1,),)
  for i in range(len(p)):
   yield p[:i]+(p[i]+(n-1,),)+p[i+1:]
def cap(n,d,fix):
 return (n+(d-d%2 if fix else d)-1)//(d-d%2 if fix else d)
with open('partition.csv','w') as f:
 w=csv.writer(f);w.writerow('n partitions fixed depth compatible min_blocks hit N5'.split())
 for n in [4,6,8,10]:
  ps=list(partitions(n))
  for fix in (0,1):
   for d in range(1,n+1):
    counts=[len(p) for p in ps if max(map(len,p))<=d and (not fix or all(sum((-1)**i for i in b)==0 for b in p))]
    if not counts:
     assert fix and d==1
     w.writerow([n,len(ps),fix,d,0,'-',0,'inf']);continue
    assert min(counts)==cap(n,d,fix)
    q=F(1,2**(min(counts)-1));N=1
    while (1-q)**N>F(1,10):N+=1
    w.writerow([n,len(ps),fix,d,len(counts),min(counts),q,N])
# Direct enumeration of ternary difference pairs vs independent two-state recurrence
with open('walk.csv','w') as f:
 w=csv.writer(f);w.writerow('m a t exact_sum'.split())
 for m in range(1,6):
  a=F(7,8);t=F(1,7)
  zero,non=1,8*a
  for j in range(m-1):zero,non=zero+t*non,8*a*t*zero+a*(1+7*t)*non
  count={}
  for s in it.product(range(9),repeat=m):
   changes=sum(i!=j for i,j in zip(s,s[1:]))
   if changes:
    key=m-s.count(0),changes
    count[key]=count.get(key,0)+1
  direct=sum(a**M*t**D*N for (M,D),N in count.items())
  assert direct==zero+non-1-8*a**m
  w.writerow([m,a,t,direct])
def draw(n,d,fix):
 perm=list(rng.permutation(n));parts=[perm[i:i+d] for i in range(0,n,d)]
 # choose viable fixed counts from a random half-filled reference
 occ=rng.permutation([0,1]*(n//2));x=np.zeros((1,n),int);p=np.ones(1)
 for b in parts:
  s=np.array([z for z in it.product([0,1],repeat=len(b)) if not fix or sum(z)==sum(occ[b])])
  idx=rng.choice(len(s),min(4,len(s)),replace=False);s=s[idx]
  prob=rng.dirichlet(np.ones(len(s))*.7)
  x=np.repeat(x,len(s),axis=0);x[:,b]=np.tile(s,(len(p),1));p=np.kron(p,prob)
 return x,p
def gram(x,r):
 B=x[:,1:]+x[:,:-1]
 return r**(((B[:,None]-B[None,:])**2).sum(-1))
def interval(x,p,r,i,j):
 # symmetric square root realization and explicit operator action
 u,z=np.unique(x[:,i:j],axis=0,return_inverse=True);p0=np.bincount(z,weights=p)
 g=u@((-1)**np.arange(i,j))
 _,idx=np.unique(u[:,1:]+u[:,:-1],axis=0,return_inverse=True)
 P=np.bincount(idx,weights=p0);rep=[np.argmax(np.where(idx==k,p0,-1)) for k in range(len(P))]
 K=gram(u[rep],r);f=g[rep];e,W=np.linalg.eigh(K)
 V=(W*np.sqrt(e))@W.T;D=np.linalg.inv(V)
 H=D@(K*((P*f)[:,None]+P*f)/(P[:,None]+P))@D
 E=V[:,idx];A=(E*g)-H@E;b=(E*A).sum(0)
 A-=E*(p0@b)
 return (A*E).sum(0)[z],(A*A).sum(0)[z]
def check(x,p,r,d):
 n=x.shape[1];g=x@((-1)**np.arange(n))
 R=gram(x,r)*np.sqrt(np.outer(p,p));e,W=np.linalg.eigh(R);e=e.clip(0)
 root=(W*np.sqrt(e))@W.T
 loss=1-np.linalg.svd((root*np.exp(1j*np.pi*g/n))@root,compute_uv=False).sum()
 Q=W.T@(g[:,None]*W);F4=.5*np.sum((e[:,None]-e)**2*Q**2/np.maximum(1e-25,e[:,None]+e))
 sizes=[2,3,n-5] if n>=8 else [3,3]
 ends=np.cumsum([0]+sizes);pairs=list(zip(ends,ends[1:]))
 b,s=map(np.array,zip(*(interval(x,p,r,i,j) for i,j in pairs)))
 v=p@(b*b).sum(0);c=p@b.sum(0)**2;t=p@s.sum(0);m=t-v+c
 assert np.max(abs(b@p))<1e-8 and c<=d*v+1e-8 and m<=d*t+1e-8
 assert F4<=m+1e-7 and loss<=F4*math.pi**2/(2*n*n)+1e-7
 return c/v if v>1e-10 else 0,F4-m,loss-F4*math.pi**2/(2*n*n)
with open('stress.csv','w') as f:
 w=csv.writer(f);w.writerow('n depth fixed r tests max_bias_ratio max_F4_minus_MSE max_loss_minus_bound'.split())
 for n,d,fix,r in it.product([6,8,10],[3,4,5],[0,1],[0.,.2,.5,.78]):
  vals=[check(*draw(n,d,fix),r,d) for _ in range(14)]
  w.writerow([n,d,fix,r,len(vals),*np.max(vals,axis=0)]);f.flush()
# Fixed matching (2i,2i+1), readout (2i,2pi(i)+1).
# Enumerate all occupation and dual-rail outcomes within the hit subspace.
with open('loops.csv','w') as f:
 w=csv.writer(f);w.writerow('k permutations c hit contrast'.split())
 for k in range(2,7):
  hist={}
  for perm in it.permutations(range(k)):
   seen=set();c=0
   for i in range(k):
    if i not in seen:
     c+=1
     while i not in seen:seen.add(i);i=perm[i]
   hits=[z for z in it.product([0,1],repeat=k) if all(z[i]+(1-z[perm[i]])==1 for i in range(k))]
   assert len(hits)==2**c
   plus=minus=0
   for signs in it.product([1,-1],repeat=k):
    # each accepted diagonal contributes one unit; two cross terms after quadrature
    parity=math.prod(signs)
    weight=len(hits)+2*parity
    if parity==1:plus+=weight
    else:minus+=weight
   assert F(plus+minus,4**k)==F(2**c,2**k) and F(plus-minus,plus+minus)==F(2,2**c)
   hist[c]=hist.get(c,0)+1
  for c in sorted(hist):w.writerow([k,hist[c],c,F(2**c,2**k),F(2,2**c)])
with open('budget24.csv','w') as f:
 w=csv.writer(f);w.writerow('n D sector b J q N5'.split())
 for D in range(2,25):
  for fix in [0,1]:
   J=cap(24,D,fix);q=F(1,2**(J-1))
   N=math.ceil(math.log(.1)/math.log1p(-float(q))) if q<1 else 1
   assert (1-q)**N<=F(1,10)<(1-q)**(N-1)
   w.writerow([24,D,fix,D-D%2 if fix else D,J,q,N])

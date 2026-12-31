import csv
import numpy as np
from scipy.optimize import linprog
I=np.eye(2);X=I[::-1];Z=np.diag([1.,-1.])
def sig(r):return [(I+r*Z+j*np.sqrt(1-r*r)*X)/2 for j in [1,-1]]
def roots(h,b,c):
 return np.sort(np.roots([1-b*b-c*c,-2*h*b,-h*h]))
def L(z,h,b,c):return z*(I+b*X+c*Z)+h*X
def classify(x,y,l,u):
 if abs(x-y)<1e-10:return 'reset'
 if min(x,y)>=u-1e-12 or max(x,y)<=l+1e-12:return 'fixed'
 if min(x,y)<l-1e-12 or max(x,y)>u+1e-12:return 'outside'
 w=lambda z:((u+l)*z-2*u*l)/(u-l)
 return 'balanced' if abs(x/w(x)+y/w(y))<1e-10 else 'unbalanced'
def matrices(q,r,x,y):
 A,B=sig(r);return q*A,(1-q)*B
def score(q,r,x,y,h,b,c,N=2048):
 A,B=matrices(q,r,x,y)
 J=.5+.25*abs(np.linalg.eigvalsh(np.kron(A,L(x,h,b,c))+np.kron(B,L(y,h,b,c)))).sum()
 def grid(rad,shift):
    a=(np.arange(N)+shift)*2*np.pi/N
    W=np.stack([np.ones(N),rad*np.cos(a),rad*np.sin(a)])
    f=lambda M:(M.trace()+W[1]*(M[0,0]-M[1,1])+2*M[0,1]*W[2])/2
    T=f(x*A+y*B);S=f(A+B)
    return W,np.maximum(abs(T),np.hypot(h*S+b*T,c*T))
 W,v=grid(1,0)
 sol=linprog(-v,A_eq=W,b_eq=[1,0,0],options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
 assert sol.success
 p=sol.x.clip(min=0);a=W@p
 lo=.5+v@p/(a[0]+np.linalg.norm(a[1:]))
 U,d=grid(1/np.cos(np.pi/N),.5)
 z=-sol.eqlin.marginals
 hi=.5+z[0]+max(0,max(d-z@U))
 assert lo<=J+1e-10 and hi>=lo-1e-10
 return J,lo,hi
def write(name,keys,rows):
 with open(name+'.csv','w') as f:
    w=csv.writer(f);w.writerow(keys.split());w.writerows(rows)
if __name__=='__main__':
 rng=np.random.default_rng(5740)
 rows=[]
 for h,b,c in [(.3,0,.8),(.3,.1,.6),(.3,-.1,.6),(.4,.2,.8)]:
    l,u=roots(h,b,c)
    x=.2;y=-x/(1+2*b*x/h)
    for a,d in [(u,l),(l,u),(u,-.2),(u,.9),(.95,l),(.95,-.95),(.2,-.2),(x,y),(.2,.2),(.55,.15)]:
        if max(abs(a),abs(d))>=1:continue
        J,lo,hi=score(.5,.8,a,d,h,b,c,8192)
        rows.append([h,b,c,l,u,a,d,classify(a,d,l,u),J,lo,hi,J-hi,J-lo])
 write('endpoints','h b c lower upper x y region joint local_lo local_hi gap_lo gap_hi',rows)
 rows2=[]
 for i in range(360):
    h,b,c=rng.uniform(.19,.38),rng.uniform(-.19,.19),rng.uniform(.3,.75)
    l,u=roots(h,b,c);q,r=rng.uniform(.2,.8),rng.uniform(.3,.87)
    a,d=rng.uniform(-.95,.95,2)
    if i%6==0:a,d=u,l
    if i%6==1:a,d=u,.45*l
    if i%6==2:a,d=.35*u,-.35*u/(1+2*b*.35*u/h)
    if i%6==3:a,d=l,(1+u)/2
    if i%6==4:a,d=u,(1+u)/2
    assert max(abs(a),abs(d))<1
    J,lo,hi=score(q,r,a,d,h,b,c)
    rows2.append([q,r,h,b,c,l,u,a,d,classify(a,d,l,u),J,lo,hi,J-hi,J-lo])
 write('random_cases','q r h b c lower upper x y region joint local_lo local_hi gap_lo gap_hi',rows2)
 for R in (rows,rows2):
    for key in sorted(set(v[-6] for v in R)):
        g=[v[-2:] for v in R if v[-6]==key]
        print(len(R),key,len(g),'positive',sum(x>1e-10 for x,y in g),'min lower',min(x for x,y in g),'max upper',max(y for x,y in g))
        if key in ('balanced','fixed','reset'):assert max(x for x,y in g)<1e-10

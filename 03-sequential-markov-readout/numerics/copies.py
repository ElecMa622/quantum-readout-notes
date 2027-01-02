from audit_D import *
def example(h,b,c,q,N=8192):
 P=L(1,h,b,c)/2;M=-L(-1,h,b,c)/2
 D=q*np.kron(P,P)-(1-q)*np.kron(M,M)
 J=.5+abs(np.linalg.eigvalsh(D)).sum()/2
 def grid(r,t):
    theta=2*np.pi*(np.arange(N)+t)/N
    W=np.stack([np.ones(N),r*np.cos(theta),r*np.sin(theta)])
    v=sum(x[:,None,None]*A for x,A in zip(W,[D[:2,:2]+D[2:,2:],D[:2,:2]-D[2:,2:],D[:2,2:]+D[2:,:2]]))/2
    return W,abs(np.linalg.eigvalsh(v)).sum(axis=1)
 W,v=grid(1,0)
 sol=linprog(-v,A_eq=W,b_eq=[1,0,0],options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
 assert sol.success
 p=sol.x.clip(min=0);a=W@p
 lo=.5+v@p/(a[0]+np.linalg.norm(a[1:]))
 U,d=grid(1/np.cos(np.pi/N),.5);z=-sol.eqlin.marginals
 hi=.5+z[0]+max(0,max(d-z@U))
 return J,lo,hi
rows=[]
for h,b,c in [(.3,.1,.6),(.3,0,.6),(.4,-.22,.7),(.5,.3,.5)]:
 l,u=roots(h,b,c)
 for name,t in [('lower',2*l/(1+l*l)),('equal',0),('balance',(l+u)/(1+l*u)),('upper',2*u/(1+u*u)),('generic',.24)]:
    q=(1+t)/2
    J,lo,hi=example(h,b,c,q)
    rows.append([h,b,c,name,q,J,lo,hi,J-hi,J-lo])
    if name in ('balance','lower','upper'):assert lo<=J+1e-10 and hi>=J-1e-10
    else:assert J>hi if name=='generic' or b!=0 else hi>=J-1e-10
write('copies','h b c type q joint local_lo local_hi gap_lo gap_hi',rows)
print('20 two-copy checks passed')

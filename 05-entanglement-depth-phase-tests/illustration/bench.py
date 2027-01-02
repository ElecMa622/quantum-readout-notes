import numpy as np, csv,itertools as it,math
from pathlib import Path
from qiskit import QuantumCircuit,transpile,qasm2
from qiskit.circuit.library import XXPlusYYGate
from qiskit.quantum_info import Statevector,DensityMatrix
from qiskit_aer.noise import depolarizing_error
from scipy.stats import binom
arms=['cat','same','shift','local']
levels={'inf':0.,'t1':math.exp(-1),'t3':math.exp(-3),'t0':1.}
def prep(a):
 q=QuantumCircuit(4)
 if a=='cat':
  q.h(1);q.cx(1,0);q.cx(1,2);q.cx(2,3);q.x(0);q.x(2)
 else:
  for j in (0,2):
   if a!='local' or j==0:q.h(j);q.cx(j,j+1)
   q.x(j)
 return q
def rd(a):
 q=QuantumCircuit(4)
 edges={'same':[(1,0),(3,2)],'cat':[(1,0),(3,2)],'shift':[(1,2),(3,0)],'local':[(0,1)]}[a]
 for i,j in edges:q.append(XXPlusYYGate(-np.pi/2,np.pi/2),[i,j])
 return q
def score(a,index):
 b=[(index>>i)&1 for i in range(4)]
 if sum(b)!=2:return 0
 if a=='local':return b[0]-b[1]
 P=[(1,2),(3,0)] if a=='shift' else [(1,0),(3,2)]
 if not all(b[i]!=b[j] for i,j in P):return 0
 return int(np.prod([b[i]-b[j] for i,j in P]))
def grid(r):
 if r==1:return [((0,0,0),1)]
 c=(r**3+r**2+r-1)/2
 p=(r-c)/(1-c)
 vals=[(0,p),(math.acos(c),(1-p)/2),(-math.acos(c),(1-p)/2)]
 return [(tuple(i for i,w in z),math.prod(w for i,w in z)) for z in it.product(vals,repeat=3)]
def build(a,h,g):
 q=prep(a);q.barrier()
 for j in range(4):q.rz(h*(-1)**j*np.pi/8,j)
 q.barrier()
 for j,t in enumerate(g):
  q.rz(t,j);q.rz(t,j+1)
 q.barrier();q.rz(-np.pi/2,0);q.compose(rd(a),inplace=True)
 return q
def exact(a,h,r):
 s=Statevector.from_instruction(prep(a)).data
 b=(np.arange(16)[:,None]>>np.arange(4))&1
 t=b[:,:-1]+b[:,1:];D=np.sum((t[:,None]-t[None,:])**2,axis=2)
 s=s*np.exp(1j*(h*np.pi/8*(b@np.array([1,-1,1,-1]))-np.pi/2*b[:,0]))
 return DensityMatrix(np.outer(s,s.conj())*r**D).evolve(rd(a)).probabilities()
def risk(x,t):
 a,b,c=x
 if a<c:a,c=c,a
 h=a+c
 if h<1e-13:return .5
 j=np.arange(t+1);p=a/h
 return np.dot(binom.pmf(j,t,min(h,1.)),binom.cdf((j-1)//2,j,p)+.5*(j%2==0)*binom.pmf(j//2,j,p))
def count(x):
 l=0;u=1
 while risk(x,u)>.05:
  u*=2
  if u>32768:return '>32768'
 while u-l>1:
  m=(u+l)//2
  if risk(x,m)>.05:l=m
  else:u=m
 return u
def compile_unit(q):
 t=transpile(q,basis_gates=['rz','sx','x','cx'],optimization_level=1,seed_transpiler=60)
 for op in t.data:
  if op.operation.name=='cx': assert (t.find_bit(op.qubits[0]).index-t.find_bit(op.qubits[1]).index)%4 in [1,3]
 return t
models=[('ideal',0,0,0),('light',.001,.01,.02),('stress',.005,.035,.06)]
errors={(name,j):depolarizing_error([p1,p2][j-1],j).to_quantumchannel() for name,p1,p2,rr in models[1:] for j in (1,2)}
def noisy(q,model):
 name,p1,p2,rr=model
 rho=DensityMatrix.from_label('0000')
 for op in q.data:
  g=op.operation
  if g.name=='barrier':continue
  idx=[q.find_bit(b).index for b in op.qubits]
  rho=rho.evolve(g,idx)
  if g.name!='rz':rho=rho.evolve(errors[name,len(idx)],idx)
 y=rho.probabilities()
 for j in range(4):y=(1-rr)*y+rr*y[np.arange(16)^(1<<j)]
 return y
if __name__=='__main__':
 Path('circuits').mkdir(exist_ok=True)
 with open('manifest.csv','w') as f,open('results.csv','w') as out,open('distribution.csv','w') as dout:
  w=csv.writer(f);w.writerow('arm tau sign mask probability file cx depth'.split())
  z=csv.writer(out);z.writerow('arm tau model cx max_error tv plus_score empty minus_score sign_sym_error risk4 risk9 n5_sym'.split())
  wd=csv.writer(dout);wd.writerow('arm tau model sign'.split()+[format(i,'04b') for i in range(16)])
  for a in arms:
   for tag,r in levels.items():
    ys=np.zeros((3,2,16));err=0
    for hi,h in enumerate([1,-1]):
     ref=exact(a,h,r)
     for i,(g,p) in enumerate(grid(r)):
      raw=build(a,h,g);u=compile_unit(raw)
      q=u.copy();q.measure_all()
      file='circuits/%s_%s_%s_%02d.qasm'%(a,tag,'P' if h==1 else 'M',i)
      Path(file).write_text(qasm2.dumps(q)+'\n')
      re=qasm2.loads(Path(file).read_text(),custom_instructions=qasm2.LEGACY_CUSTOM_INSTRUCTIONS).remove_final_measurements(inplace=False)
      y=Statevector.from_instruction(re).probabilities()
      err=max(err,max(abs(y-Statevector.from_instruction(raw).probabilities())))
      cx=u.count_ops()['cx']
      w.writerow([a,tag,h,i,p,file,cx,u.depth()])
      ys[0,hi]+=p*y
      for j,mo in enumerate(models[1:],1):ys[j,hi]+=p*noisy(re,mo)
     err=max(err,max(abs(ref-ys[0,hi])))
    assert err<1e-10
    for idx,(name,*_) in enumerate(models):
     U=ys[idx]
     for h,y in zip([1,-1],U):wd.writerow([a,tag,name,h,*y])
     S=np.array([score(a,i) for i in range(16)])
     X=np.array([[max(0,y[S==j].sum()) for j in (1,0,-1)] for y in U]);X/=X.sum(1)[:,None]
     diff=max(abs(X[0]-X[1,::-1]));avg=(X[0]+X[1,::-1])/2
     assert avg[0]>=avg[2]-1e-10
     z.writerow([a,tag,name,cx,err,.5*sum(abs(U[0]-U[1])),*avg,diff,risk(avg,4),risk(avg,9),count(avg)])
     out.flush()

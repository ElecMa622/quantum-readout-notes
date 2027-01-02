from bench import arms,score
from pathlib import Path
import json,sys
def decide(rows,ties):
 expected={(b,a,j) for b in range(400) for a in arms for j in range(9)}
 vals={}
 for b,a,j,f,s in rows:
  if (b,a,j) not in expected or f not in (-1,1) or len(s)!=4 or set(s)-set('01'):raise ValueError('invalid record')
  expected.remove((b,a,j));vals[b,a,j]=f*score(a,int(s,2))
 if expected:raise ValueError('missing records')
 def pred(b,a,n):
  t=sum(vals[b,a,j] for j in range(n))
  return (1 if t>0 else -1) if t else ties[b][arms.index(a)][int(n==9)]
 return [{a:[pred(b,a,4),pred(b,a,9)] for a in arms} for b in range(400)]
if __name__=='__main__':
 d=Path(sys.argv[1]);read=lambda s:json.loads((d/s).read_text())
 with (d/'decisions.json').open('x') as f:json.dump(decide(read('blind.json'),read('ties.json')),f)

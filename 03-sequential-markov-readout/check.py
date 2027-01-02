import sys,csv,math,tempfile,subprocess,shutil
from pathlib import Path
src=Path(__file__).resolve().parent/'numerics'
with tempfile.TemporaryDirectory() as tmp:
 d=Path(tmp)
 for f in list(src.glob('*.py'))+[src/'old_bounds.csv']: shutil.copy(f,d)
 for s in 'reproduce audit_D multiround copies compatibility extensions'.split():
  subprocess.run([sys.executable,s+'.py'],cwd=d,check=True,stdout=subprocess.DEVNULL)
 for f in sorted(src.glob('*.csv')):
  if f.name=='old_bounds.csv': continue
  def rows(p):return list(csv.reader(p.read_text().splitlines()))
  a,b=rows(f),rows(d/f.name)
  assert len(a)==len(b)
  e=0
  for x,y in zip(a,b):
   assert len(x)==len(y)
   for u,v in zip(x,y):
    try: i,j=float(u),float(v)
    except ValueError:
     assert u==v
     continue
    assert math.isfinite(i) and math.isfinite(j) and math.isclose(i,j,rel_tol=1e-8,abs_tol=1e-9),(f,u,v)
    e=max(e,abs(i-j))
  print(f.name,len(a)-1,e)
 groups=[]
 for name in ['endpoints','random_cases']:
  with (d/(name+'.csv')).open() as fh:
   groups.extend(csv.DictReader(fh))
 assert len(groups)==396
 strict=[a for a in groups if a['region'] in ('outside','unbalanced')]
 assert len(strict)==178 and min(float(a['gap_lo']) for a in strict)>0
 assert all(float(a['gap_lo'])<=1e-8 and float(a['gap_hi'])>=-1e-8 for a in groups if a not in strict)
 print('178 strict, 218 consistent with equality')

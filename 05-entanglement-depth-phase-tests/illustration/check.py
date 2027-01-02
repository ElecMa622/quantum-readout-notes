import json,csv
from pathlib import Path
from score import decide
from scipy.stats import binom
assert binom.cdf(11,400,.05)<.025<binom.cdf(12,400,.05)
for name in ['ideal','noisy']:
 d=Path(name)
 def read(s):return json.loads((d/s).read_text())
 h=read('private/truth.json');rows=[]
 for i in range(4):
  plan=read('private/plan%d.json'%i);raw=read('private/raw%d.json'%i)
  assert read('private/job%d.json'%i)['status']=='done'
  assert len(plan)==len(raw)
  for (idx,slots),bits in zip(plan,raw):
   assert len(slots)==len(bits)
   for (b,a,j,f),s in zip(slots,bits):
    assert b//100==i and ['cat','same','shift','local'][idx//54]==a and h[b]*f==2*((idx//27)%2)-1
    rows.append([b,a,j,f,s])
 assert len(rows)==14400 and sorted(rows)==read('blind.json')
 ties=read('ties.json');z=decide(rows,ties);assert z==read('decisions.json')
 for bad in [rows[:-1],rows+[rows[0]], [rows[0][:-1]+['100x']]+rows[1:]]:
  try:decide(bad,ties)
  except ValueError:continue
  raise RuntimeError('malformed inputs accepted')
 print(name,read('report.json'))
r=list(csv.DictReader(open('rep.csv')))
print(sum(int(t['tests']) for t in r),max(float(t['bias_ratio']) for t in r),max(float(t['F4_minus_mse']) for t in r))

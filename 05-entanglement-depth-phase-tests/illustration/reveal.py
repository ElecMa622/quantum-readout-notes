from pathlib import Path
from scipy.stats import binom,beta
import json,sys
d=Path(sys.argv[1]);read=lambda s:json.loads((d/s).read_text())
z=read('decisions.json');h=read('private/truth.json')
assert len(z)==len(h)==400
def err(a,j):return [int(row[a][j]!=t) for row,t in zip(z,h)]
a,b=err('same',0),err('shift',0)
win=sum(i>j for i,j in zip(a,b));loss=sum(i<j for i,j in zip(a,b))
m=sum(err('shift',1));p=binom.sf(win-1,win+loss,.5);q=binom.cdf(m,400,.05)
report=dict(errors4_9={k:[sum(err(k,i)) for i in [0,1]] for k in z[0]},wins=win,losses=loss,p_relative=p,p_absolute=q,upper975=beta.ppf(.975,m+1,400-m) if m<400 else 1,passes=bool(max(p,q)<=.025))
print(report);(d/'report.json').write_text(json.dumps(report,indent=2))

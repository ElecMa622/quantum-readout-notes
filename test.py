"""Run from any directory. Uses temporary output and never rewrites reference files."""
import argparse,csv,math,sys,tempfile,subprocess
from pathlib import Path
base=Path(__file__).resolve().parent
if not __debug__:raise SystemExit("Run without -O so that verification assertions are active.")
p=argparse.ArgumentParser()
p.add_argument('--full',action='store_true',help='also run repeated-displacement-readout simulations and budget search')
p.add_argument('--raw',type=Path,help='directory containing both original DTU HDF5 files')
args=p.parse_args()
def equal(x,y):
    if x==y:return True
    try:return math.isclose(float(x),float(y),rel_tol=1e-8,abs_tol=1e-10)
    except ValueError:return False
def compare(name):
    def read(p):
        with p.open(newline='') as f:return list(csv.reader(f))
    a,b=read(base/'repeated-displacement-readout/results'/name),read(tmp/name)
    assert len(a)==len(b),name
    for i,(u,v) in enumerate(zip(a,b),1):
        assert len(u)==len(v) and all(equal(x,y) for x,y in zip(u,v)),(name,i,u,v)
    print('PASS',name,len(b)-1,'rows')
with tempfile.TemporaryDirectory() as wd:
    tmp=Path(wd)
    def run(script,*paths):
        return subprocess.run([sys.executable,str(base/script),*map(str,paths)],cwd=tmp,check=True,stdout=subprocess.PIPE,text=True).stdout
    result=run('memory-flag-readout/verify.py')
    assert '1000 cumulative' in result and '201 points' in result
    def table(s):
        return {tuple(t[:2]):float(t[3]) for line in s.splitlines() if len(t:=line.split())==4 and t[0].isdigit()}
    t=table(result)
    assert len(t)==9 and max(t,key=t.get)==('1','2')
    gain=t['1','2']-t['1','1']
    threshold=float(result.splitlines()[0].split()[1])
    assert abs(gain-.43538643177)<1e-9 and abs(threshold-.12773958089728)<1e-12
    print('PASS memory-flag-readout: threshold %.6f%%, gain %.6f percentage points'%(100*threshold,gain))
    if args.full:
        for script in ('audit','direct','validate'):run('repeated-displacement-readout/code/'+script+'.py')
        for name in ('audit','design','check','validation','sensitivity'):compare(name+'.csv')
        with (tmp/'audit.csv').open() as f:rows=list(csv.DictReader(f))
        for probe,cost in [('vac',445),('sq',65)]:
            group=[r for r in rows if r['probe']==probe]
            cheaper=[r for r in group if int(r['cost'])<cost]
            assert {int(r['m']) for r in cheaper}==set(range(1,min(129,cost)))
            assert all(int(r['n'])==(cost-1)//int(r['m']) for r in cheaper)
            assert max(float(r['upper_success']) for r in cheaper)<2/3
            assert any(int(r['cost'])==cost and float(r['lower_success'])>2/3 for r in group)
        print('PASS repeated-displacement-readout: fixed-batch numerical budgets 445 and 65')
    if args.raw:
        paths=[args.raw.resolve()/row.split()[1] for row in (base/'repeated-displacement-readout/code/raw.sha256').read_text().splitlines()]
        run('repeated-displacement-readout/code/blocks.py',*paths)
        compare('blocks.csv')
    else:print('SKIP repeated-displacement-readout Table 4. Supply --raw DIRECTORY to check the two DTU inputs.')

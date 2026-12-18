from pathlib import Path
import subprocess,json,time
o=Path(__file__).resolve().parent
def compile(n):
 r=subprocess.run(['c++','-std=c++20','-O3','-ffp-contract=off','-I'+str(o/'shim'),str(o/(n+'.cpp')),'-o',str(o/n)],capture_output=True,text=True)
 (o/(n+'.compile.log')).write_text(r.stdout+r.stderr);assert r.returncode==0,(n,r.stderr)
def run(n,args):
 t=time.monotonic();r=subprocess.run([str(o/n),*args],capture_output=True,text=True)
 return dict(program=n,args=args,exit=r.returncode,seconds=time.monotonic()-t,stdout=r.stdout,stderr=r.stderr)
for n in ['T202','B200-finite','B200-tail','T201c']:
 compile(n);print('compiled',n,flush=True)
for n in ['T202','B200-finite','B200-tail']:
 r=run(n,[]);(o/(n+'.replay.out')).write_text(r['stdout']);(o/(n+'.replay.err')).write_text(r['stderr'])
 print(json.dumps({k:v for k,v in r.items() if k not in ['stdout','stderr']}),flush=True);assert r['exit']==0,r
args=[x.split() for x in (o/'T201c.args').read_text().splitlines() if x.strip()]
old=(o/'T201c.out').read_text().splitlines();assert len(args)==104
done={}
if (o/'T201c.replay.jsonl').exists():
 for line in (o/'T201c.replay.jsonl').read_text().splitlines():
  oldentry=json.loads(line)
  if oldentry['exit']==0:done[oldentry['index']]=oldentry
tot=[0,0,0,0];match=0
for i,a in enumerate(args):
 r=done.get(i+1)
 if r is None:
  r=run('T201c',a)
  with (o/'T201c.replay.jsonl').open('a') as f:f.write(json.dumps({'index':i+1,**r})+'\n')
 assert r['exit']==0,r
 got=r['stdout'].split();assert got[0]=='1',r
 if got[:5]==old[2*i+1].split()[:5]:match+=1
 for j in range(3):tot[j]+=int(got[j+1])
 tot[3]=max(tot[3],int(got[4]))
 print('T201c',i+1,'counts',tot,'exact-count-matches',match,flush=True)
print('COMPLETE',tot,match,flush=True)

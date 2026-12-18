"""Resumable single-worker replay. Successful ids are never repeated.
Run after run_priority.py has finished. All inputs are owned immutable copies.
"""
from pathlib import Path
import subprocess,json,time,sys
o=Path(__file__).resolve().parent
jobs=json.loads((o/'remaining-large-manifest.json').read_text())
order=['T205','T203','R198','R196','R197','T204','T206','T192','T193','T194','T195','T197','T198','T200','R201','R200','R199','T199','T199b']
jobs.sort(key=lambda j:(-1 if j['program']=='T201c-large' else order.index(j['program'].removesuffix('-large')),j['id'].split(':')[-2] if ':' in j['id'] else j['id'],int(j['id'].split(':')[-1]) if j['id'].split(':')[-1].isdigit() else 0))
log=o/'remaining.replay.jsonl';done={}
if log.exists():
 for line in log.read_text().splitlines():
  v=json.loads(line)
  if v['exit']==0:done[v['id']]=v
compiled=set()
for j in jobs:
 if j['id'] in done:continue
 n=j['program']
 if n not in compiled:
  executable=o/n;source=o/(n+'.cpp')
  if not executable.exists() or executable.stat().st_mtime<source.stat().st_mtime:
   r=subprocess.run(['c++','-std=c++20','-O3','-ffp-contract=off','-I'+str(o/'shim'),str(source),'-o',str(executable)],capture_output=True,text=True)
   (o/(n+'.compile.log')).write_text(r.stdout+r.stderr);assert r.returncode==0,(n,r.stderr)
  compiled.add(n);print('compiled',n,flush=True)
 t=time.monotonic();r=subprocess.run([str(o/n),*j['args']],capture_output=True,text=True)
 entry={**j,'exit':r.returncode,'seconds':time.monotonic()-t,'stdout':r.stdout,'stderr':r.stderr}
 if j['expected'] is not None:entry['count_match']=r.stdout.split()[:5]==j['expected']
 with log.open('a') as f:f.write(json.dumps(entry)+'\n')
 assert r.returncode==0,entry
 if n not in ['T203','T205']:assert r.stdout.split()[0]=='1',entry
 done[j['id']]=entry
 print(j['id'],r.returncode,'wall',round(entry['seconds'],3),'matched',entry.get('count_match'),'completed',len(done),len(jobs),flush=True)
print('ALL REMAINING JOBS COMPLETE',len(done),flush=True)

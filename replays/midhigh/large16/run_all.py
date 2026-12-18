#!/usr/bin/env python3
"""Durable single-worker entrypoint for the R294 derivative replay.
  python3 run_all.py --status
  python3 run_all.py             # safely refuses a duplicate live run
Successful JSONL records are reused. Each child program is sequential.
"""
from pathlib import Path
import sys,json,subprocess,os,fcntl
p=Path(__file__).resolve().parent
def records(name):
 f=p/name
 return [json.loads(x) for x in f.read_text().splitlines() if x.strip()] if f.exists() else []
r=records('T201c.replay.jsonl');v=records('remaining.replay.jsonl')
print(json.dumps({'T201c_completed':len({x['index'] for x in r if x['exit']==0}),'T201c_required':104,'large_completed':len({x['id'] for x in v if x['exit']==0}),'large_required':1465,'failures':[x.get('id',x.get('index')) for x in r+v if x['exit']!=0]}),flush=True)
if '--status' in sys.argv:sys.exit(0)
if len({x['index'] for x in r if x['exit']==0})==104 and len({x['id'] for x in v if x['exit']==0})==1465 and all(x['exit']==0 for x in r+v):
 print('All scheduled checks are already complete. No checker launched.',flush=True);sys.exit(0)
with (p/'run-all.lock').open('w') as lock:
 try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 except BlockingIOError:print('Another durable replay is active.');sys.exit(0)
 for name,log in [('run_priority.py','priority-resume.log'),('run_remaining.py','remaining.log')]:
  with (p/log).open('a') as f:
   completed=subprocess.run([sys.executable,'-u',str(p/name)],cwd=p,stdout=f,stderr=subprocess.STDOUT)
  if completed.returncode:raise SystemExit(completed.returncode)
 print('All scheduled derivative jobs finished successfully.',flush=True)

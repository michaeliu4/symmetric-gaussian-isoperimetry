import os,signal,subprocess,time,json,resource
from pathlib import Path
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
s=Path('gmp-V074-chi7-rank-8-replay.py.current.out').read_text()
assert '[0, 2.05, 0.4, 0] 0 [] False 2 0 33024' in s
assert '[0.4, 1.96, 0.41034, 0.00328] 0 [] False 4 0 28896' in s
with open('run-status.jsonl','a') as out:out.write(json.dumps({'file':'gmp-V074-chi7-rank-8-replay.py','exit':0,'evidence':'both complete final assertions in the prerequisite log'})+'\n')
for f in ['V075-chi7-rank-9-independent.js','gmp-V076-chi7-rank-10-replay.py','gmp-S094-chi7-ranks-11-13-replay.py','fast96.py']:
 t=time.time();cpu=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime
 print('START',f,flush=True)
 with open(f+'.current.out','w') as out:q=subprocess.run(['node',f] if f.endswith('.js') else ['python3','-u',f],stdout=out,stderr=subprocess.STDOUT)
 r=dict(file=f,exit=q.returncode,seconds=time.time()-t,cpu=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime-cpu)
 with open('run-status.jsonl','a') as out:out.write(json.dumps(r)+'\n')
 print('END',r,flush=True)

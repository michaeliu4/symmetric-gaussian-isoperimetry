from pathlib import Path
import subprocess,os,json,time
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
jobs=['gmp-V074-chi7-rank-8-replay.py','V075-chi7-rank-9-independent.js','gmp-V076-chi7-rank-10-replay.py','gmp-S094-chi7-ranks-11-13-replay.py','gmp-G103-chi7-ranks-36-40-replay.py','gmp-G104-chi7-ranks-29-35-replay.py','gmp-G105-chi7-ranks-14-16-replay.py','gmp-G106A-chi7-replay.py','gmp-G106B-chi7-replay.py','gmp-G106C-chi7-replay.py']
for f in jobs:
 start=time.time(); print('START',f,flush=True)
 with open(f+'.current.out','w') as out:
  q=subprocess.run(['node',f] if f.endswith('.js') else ['python3','-u',f],stdout=out,stderr=subprocess.STDOUT)
 record=dict(file=f,exit=q.returncode,seconds=time.time()-start)
 with open('run-status.jsonl','a') as out:out.write(json.dumps(record)+'\n')
 print('END',record,flush=True)

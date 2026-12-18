"""Sequential extension queue; waits for phase one before using the CPU."""
from pathlib import Path
import os,subprocess,time,json,sys
p=Path(__file__).resolve().parent
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
while True:
 try:
  if len(json.loads((p/'run-status.json').read_text()))==21:break
 except (FileNotFoundError,json.JSONDecodeError):pass
 time.sleep(10)
names=['R099-rational-shifted-price-replay.py','R096-rational-covariance-price-replay.py','R094-strict.js','V065-replay-1.py','V059-adapted.py','V061-independent.py','T093-rational-sign-replay.py','T094-rational-sign-replay.py']
results=[]
for name in names:
 start=time.time();print('START',name,flush=True)
 with (p/(name+'.out')).open('w') as out:
  c=subprocess.run(['node' if name.endswith('.js') else sys.executable,str(p/name)],cwd=p,stdout=out,stderr=subprocess.STDOUT)
 results.append(dict(file=name,exit=c.returncode,seconds=time.time()-start));(p/'followup-status.json').write_text(json.dumps(results,indent=2));print('DONE',results[-1],flush=True)

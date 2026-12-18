from pathlib import Path
import os,subprocess,time,json,sys
p=Path(__file__).resolve().parent
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
names=['V066-rational-sign-replay-1.py','V063-rational-sign-replay-1.py','V064-rational-sign-replay-1.py','G085-rational-sign-replay.py','G087-rational-sign-replay.py','G088-rational-sign-replay.py','G089-rational-sign-replay.py','G090-rational-sign-replay.py','V067-rational-sign-replay.py','V069-rational-sign-replay.py','V066-rational-sign-replay-2.py','V062-rational-sign-replay-1.py','V063-rational-sign-replay-2.py','V064-rational-sign-replay-2.py','T095-rational-sign-replay.py','S097-chi4-ranks-seven-nine-replay.py','S083-rational-sign-replay-1.js','G077-rational-sign-replay-1.js','S089-rational-sign-replay-1.js','R094-rational-adverse-support-replay.js','S095-rational-support-replay.js']
results=[]
for name in names:
 start=time.time(); print('START',name,flush=True)
 with (p/(name+'.out')).open('w') as out:
  c=subprocess.run(['node' if name.endswith('.js') else sys.executable,str(p/name)],cwd=p,stdout=out,stderr=subprocess.STDOUT)
 results.append(dict(file=name,exit=c.returncode,seconds=time.time()-start))
 (p/'run-status.json').write_text(json.dumps(results,indent=2));print('DONE',results[-1],flush=True)

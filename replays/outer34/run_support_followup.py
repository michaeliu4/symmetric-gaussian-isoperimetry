from pathlib import Path
import os,subprocess,time,json,sys
p=Path(__file__).resolve().parent
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
while True:
 try:
  if len(json.loads((p/'followup-status.json').read_text()))==12:break
 except (FileNotFoundError,json.JSONDecodeError):pass
 time.sleep(10)
res=[]
for name in ['S081-independent.py','S081-S082-S084-independent.py']:
 start=time.time();print('START',name,flush=True)
 with (p/(name+'.out')).open('w') as out:c=subprocess.run([sys.executable,str(p/name)],cwd=p,stdout=out,stderr=subprocess.STDOUT)
 res.append(dict(file=name,exit=c.returncode,seconds=time.time()-start));(p/'support-followup-status.json').write_text(json.dumps(res,indent=2));print('DONE',res[-1],flush=True)

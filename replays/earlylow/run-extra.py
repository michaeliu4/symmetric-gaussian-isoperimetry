from pathlib import Path
import sys,os,subprocess,time,json
p=Path(__file__).resolve().parent
names=['S99w-decimal.py','G286-decimal.py','G287-decimal.py','R236-decimal.py','additional-scalars.py','S99o0.py']
results=[];env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONUNBUFFERED='1')
for name in names:
 print('START',name,flush=True);start=time.monotonic()
 with (p/(name+'.log')).open('w') as f:
  try:code=subprocess.run(['node' if name.endswith('.js') else sys.executable,str(p/name)],cwd=p,env=env,stdout=f,stderr=subprocess.STDOUT,timeout=1800).returncode
  except subprocess.TimeoutExpired:code='timeout'
 r={'file':name,'exit':code,'seconds':round(time.monotonic()-start,2)};results.append(r);(p/'run-extra-status.json').write_text(json.dumps(results,indent=2)+'\n');print('END',r,flush=True)

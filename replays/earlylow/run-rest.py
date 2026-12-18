from pathlib import Path
import sys,os,subprocess,time,json
p=Path(__file__).resolve().parent
names=['G288.py','S99u.py','S99w.py','S99w.js','R329.py','R331.py','R332.py','G286-moments.py','G287-moments.py','G287-radial.py','G286.py','G287.py','R235.js','R236.py','T239-flint.py','T239a-flint.py','S99ya-warm.py','V247-warm.py']
results=[];env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONUNBUFFERED='1')
for name in names:
 print('START',name,flush=True);start=time.monotonic()
 with (p/(name+'.log')).open('w') as f:
  try:code=subprocess.run(['node' if name.endswith('.js') else sys.executable,str(p/name)],cwd=p,env=env,stdout=f,stderr=subprocess.STDOUT,timeout=1800).returncode
  except subprocess.TimeoutExpired:code='timeout'
 r={'file':name,'exit':code,'seconds':round(time.monotonic()-start,2)};results.append(r);(p/'run-rest-status.json').write_text(json.dumps(results,indent=2)+'\n');print('END',r,flush=True)

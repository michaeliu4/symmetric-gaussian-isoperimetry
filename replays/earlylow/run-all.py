from pathlib import Path
import subprocess,sys,os,time,json
root=Path(__file__).resolve().parent
names=['R333.py','R334.py','R335.py','R336.py','T237.py','V248.py','S99y.py','S99ya.py','V247.py','T239.py','T239a.py','G288.py','S99u.py','S99w.py','S99w.js','R329.py','R331.py','R332.py','G286-moments.py','G287-moments.py','G287-radial.py','G286.py','G287.py','R235.js','R236.py']
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONUNBUFFERED='1')
results=[]
for name in names:
    start=time.monotonic()
    print('START',name,flush=True)
    with (root/(name+'.log')).open('w') as log:
        try:
            r=subprocess.run(['node' if name.endswith('.js') else sys.executable,str(root/name)],cwd=root,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=900)
            code=r.returncode
        except subprocess.TimeoutExpired:
            code='timeout'
    record={'file':name,'exit':code,'seconds':round(time.monotonic()-start,2)}
    results.append(record)
    (root/'run-status.json').write_text(json.dumps(results,indent=2)+'\n')
    print('END',record,flush=True)

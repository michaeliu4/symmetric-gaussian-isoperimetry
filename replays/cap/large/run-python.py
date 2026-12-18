import os,subprocess,time,json,sys
from pathlib import Path
root=Path(__file__).resolve().parent;src=root.parents[2]/'src'
items=[('G243-replay.py','G243-data.md'),('R290.py','R290-data.md'),('G244-replay.py','G243-data.md'),('G245a-replay.py',None),('B197-uplift-24.py',None),('B197-uplift-25.py',None),('R291.py',None),('R293.py',None),('R293b.py',None),('R293c.py',None),('R293d.py',None),('R292K.py',None)]
for name,arg in items:
    (root/name).write_bytes((src/name).read_bytes())
    if arg:(root/arg).write_bytes((src/arg).read_bytes())
    t=time.monotonic()
    with (root/(name+'.out')).open('w') as out,(root/(name+'.err')).open('w') as err:
        result=subprocess.run([sys.executable,'-u',str(root/name)]+([str(root/arg)] if arg else []),cwd=root,stdout=out,stderr=err,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
    print(json.dumps(dict(name=name,arg=arg,exit=result.returncode,seconds=time.monotonic()-t)),flush=True)
    if result.returncode:print('FAILED; continuing independent checks',name,flush=True)

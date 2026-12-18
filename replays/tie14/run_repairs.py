import os,time,pathlib,subprocess,json,hashlib
base=pathlib.Path(__file__).resolve().parent
results=[]
for name in ['G277-compat.py','T234-compat.py','V239-compat.py','independent_checks.py']:
    start=time.time();sha=hashlib.sha256((base/name).read_bytes()).hexdigest()
    with (base/(name+'.final.log')).open('w') as out:
        p=subprocess.run(['python3','-u',name],cwd=base,stdout=out,stderr=subprocess.STDOUT,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
    assert sha==hashlib.sha256((base/name).read_bytes()).hexdigest(),'source changed during replay'
    r={'file':name,'sha256':sha,'exit':p.returncode,'seconds':time.time()-start}
    results.append(r);print(json.dumps(r),flush=True)
    (base/'repair-replay-status.json').write_text(json.dumps(results,indent=2)+'\n')

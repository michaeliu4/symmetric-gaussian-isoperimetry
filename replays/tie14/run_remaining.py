import os, time, subprocess, json, pathlib, hashlib
base=pathlib.Path(__file__).resolve().parent
files=['V242-exact.py','independent_checks.py','S99d-independent-endpoints.js','G269-independent-endpoints.js','G273.py','G274.py','G275.py','G276-radial.py','G277-radial.py','G277.py','T234.py','G276.py','V239.py','T232.py','T230.py','R224.py','V236.py','R223.py','V235.py']
results=[]
for name in files:
    start=time.time()
    with (base/(name+'.log')).open('w') as out:
        p=subprocess.run(['node' if name.endswith('.js') else 'python3','-u',name] if not name.endswith('.js') else ['node',name],cwd=base,stdout=out,stderr=subprocess.STDOUT,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
    r={'file':name,'sha256':hashlib.sha256((base/name).read_bytes()).hexdigest(),'exit':p.returncode,'seconds':time.time()-start}
    results.append(r);print(json.dumps(r),flush=True)
    (base/'replay-status.json').write_text(json.dumps(results,indent=2)+'\n')

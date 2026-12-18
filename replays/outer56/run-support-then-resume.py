from pathlib import Path
import os,signal,subprocess,time,json,sys
p=Path(__file__).resolve().parent
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
names=['R103-104-chi5-support-replay.js','R110-chi5-short-support-replay.js','R111-112-chi6-support-replay.js','R113-chi6-caps-replay.py','R113a-chi6-caps-replay.py','R114-chi6-sharp-support-replay.js','R115-chi6-hazard-caps-replay.py','independent-R105-all-rows.py']
for name in names:
    print('START SUPPORT',name,flush=True);start=time.time()
    with (p/(name+'.current.out')).open('w') as f:
        result=subprocess.run(['node' if name.endswith('.js') else sys.executable,str(p/name)],cwd=p,stdout=f,stderr=subprocess.STDOUT)
    record={'file':name,'exit':result.returncode,'seconds':time.time()-start}
    with (p/'support-runs.jsonl').open('a') as f:f.write(json.dumps(record)+'\n')
    print('DONE SUPPORT',record,flush=True)

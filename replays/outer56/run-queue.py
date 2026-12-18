from pathlib import Path
import json,os,subprocess,time,sys
p=Path(__file__).resolve().parent
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
for name in json.loads((p/'queue.json').read_text()):
 t=time.time()
 print('START',name,flush=True)
 with (p/(name+'.current.out')).open('w') as f:
  result=subprocess.run([sys.executable,'-u',str(p/name)],cwd=p,stdout=f,stderr=subprocess.STDOUT)
 record={'file':name,'exit':result.returncode,'seconds':time.time()-t}
 with (p/'runs.jsonl').open('a') as f:f.write(json.dumps(record)+'\n')
 print('DONE',record,flush=True)

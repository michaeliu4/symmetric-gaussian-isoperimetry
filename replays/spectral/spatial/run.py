from pathlib import Path
import json,os,subprocess,time,sys
p=Path(__file__).resolve().parent;os.chdir(p)
env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1','VECLIB_MAXIMUM_THREADS':'1'}
jobs=json.loads((p/'jobs.json').read_text());rp=p/'results.json';res=json.loads(rp.read_text()) if rp.exists() else []
for i,job in enumerate(jobs):
 if any(r['index']==i and r.get('returncode')==0 for r in res):continue
 log=f'{i:02d}-{Path(job[0]).stem}.out';t=time.monotonic();(p/'running.json').write_text(json.dumps({'index':i,'job':job,'log':log,'pid':os.getpid()},indent=2)+'\n');print('START',i,job,flush=True)
 with (p/log).open('w') as f:r=subprocess.run([sys.executable,'-u',*job],stdout=f,stderr=subprocess.STDOUT,env=env)
 rec={'index':i,'job':job,'returncode':r.returncode,'elapsed_s':round(time.monotonic()-t,3),'log':log};res=[x for x in res if x['index']!=i]+[rec];rp.write_text(json.dumps(res,indent=2)+'\n');print('END',rec,flush=True)
 if r.returncode:print('FAILED',i,flush=True)
(p/'running.json').write_text(json.dumps({'complete':True,'jobs':len(jobs)},indent=2)+'\n')

from pathlib import Path
import os,subprocess,time,json
p=Path.cwd();env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1');rows=[]
for name in ['independent-apertures-tail.py','aperture-supplement.py']:
 t=time.monotonic()
 with (p/(name+'.out')).open('w') as f:r=subprocess.run(['python3','-u',name],cwd=p,env=env,stdout=f,stderr=subprocess.STDOUT)
 rows.append({'file':name,'exit':r.returncode,'seconds':time.monotonic()-t});(p/'tail-status.json').write_text(json.dumps(rows,indent=2)+'\n');print(rows[-1],flush=True)

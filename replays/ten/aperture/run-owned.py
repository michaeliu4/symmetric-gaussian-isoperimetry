from pathlib import Path
import subprocess,os,time,json
p=Path.cwd();env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
rows=[]
for name in ['independent_apertures.py','support-all-strict.js','G076-independent.py','S081-independent.py','S081-S082-S084-independent.py']:
 t=time.monotonic()
 with (p/(name+'.out')).open('w') as f:
  r=subprocess.run(['node' if name.endswith('.js') else 'python3','-u',name] if not name.endswith('.js') else ['node',name],cwd=p,env=env,stdout=f,stderr=subprocess.STDOUT)
 rows.append({'file':name,'exit':r.returncode,'seconds':time.monotonic()-t});(p/'status.json').write_text(json.dumps(rows,indent=2)+'\n');print(rows[-1],flush=True)

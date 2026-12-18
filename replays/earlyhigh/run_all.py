"""Replay the owned audit serially. Replaces only logs in this directory."""
from pathlib import Path
import os,subprocess,time,json
P=Path(__file__).resolve().parent
(P/'logs').mkdir(exist_ok=True)
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
originals=['R216','S99n','S99o','S99p','S99q','S99s','S99o0','T214','T222a','T222b','R312','R314','R315','R316','R317','R318','R319','R320','R321','R322','R323','R325','R327']
commands=[(s,['python3',str(P/'original'/(s+'.py'))]) for s in originals]
commands.append(('R306-js',['node',str(P/'original/R306.js')]))
commands.extend((s,['python3',str(P/(s+'.py'))]) for s in ['feedback','angular_exterior','moment_clocks','r313_clocks','actual_centers','g270_repair','tails','precompression','check_radial_logs'])
summary=[]
for name,cmd in commands:
 t=time.time()
 with (P/'logs'/(name+'.out')).open('w') as f:r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,env=env)
 summary.append({'name':name,'exit':r.returncode,'seconds':time.time()-t})
 (P/'logs/full-summary.json').write_text(json.dumps(summary,indent=2))
 print(summary[-1],flush=True)
 if r.returncode:raise SystemExit(r.returncode)

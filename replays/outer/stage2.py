"""Single-process sequential outer audit; every child exit is durably recorded."""
import subprocess, os, json, time
from pathlib import Path
env=os.environ.copy()
for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']:
    env[name]='1'
jobs=[
 ['python3','transfer_bounds.py'],
 ['python3','independent_extra_caps.py'],
 ['python3','V82-chi8-rank-21-input-preflight.py'],
 ['python3','V82B-chi8-22-to-25-input-preflight.py'],
 ['python3','G108-chi8-exact-aperture-preflight.py'],
 ['python3','G109-chi8-exact-aperture-preflight.py'],
 ['python3','G110-chi8-rank-34-input-preflight.py'],
 ['python3','G113-chi8-rank-33-input-preflight.py'],
 ['python3','G115-chi8-26-32-upper-preflight.py'],
 ['python3','G116-chi8-ranks-26-32-lower-preflight.py','A','B','C'],
 ['node','V078-strict.js'],
 ['node','S097-strict.js'],
]
ledger=[]
for i,cmd in enumerate(jobs):
    out=f'stage2-{i:02d}.out'
    row={'index':i,'command':cmd,'output':out,'start_unix':time.time(),'status':'running'}
    ledger.append(row)
    Path('stage2-status.json').write_text(json.dumps(ledger,indent=2)+'\n')
    with open(out,'w') as stream:
        proc=subprocess.Popen(cmd,stdout=stream,stderr=subprocess.STDOUT,env=env)
        row['pid']=proc.pid
        Path('stage2-status.json').write_text(json.dumps(ledger,indent=2)+'\n')
        row['exit_code']=proc.wait()
    row['end_unix']=time.time();row['status']='passed' if row['exit_code']==0 else 'failed'
    Path('stage2-status.json').write_text(json.dumps(ledger,indent=2)+'\n')
    print(i,row['status'],out,flush=True)

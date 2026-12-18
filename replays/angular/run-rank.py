from pathlib import Path
import subprocess,os
p=Path(__file__).parent
for f in ['R184a-replay.js','R184.py','R180.py']:
 r=subprocess.run(['node' if f.endswith('.js') else 'python3',str(p/'original'/f)],capture_output=True,text=True,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
 (p/(f+'.log')).write_text(r.stdout+'\nSTDERR\n'+r.stderr)
 print(f,r.returncode,len(r.stdout),flush=True)
 assert r.returncode==0

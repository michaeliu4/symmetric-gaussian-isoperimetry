from pathlib import Path
import subprocess,sys,json,time
p=Path(__file__).resolve().parent
t=time.time()
with (p/'S101-chi5-ranks-7-9-replay.py.current.out').open('w') as f:
 r=subprocess.run([sys.executable,'-u',str(p/'S101-chi5-ranks-7-9-replay.py')],cwd=p,stdout=f,stderr=subprocess.STDOUT)
with (p/'recovery-runs.jsonl').open('a') as f:f.write(json.dumps({'file':'S101-chi5-ranks-7-9-replay.py','exit':r.returncode,'seconds':time.time()-t,'reason':'exact FLINT replaces incomplete GMP performance run'})+'\n')
assert r.returncode==0
from pathlib import Path
from flint_adapter import run
run(Path(__file__).resolve().parent/'originals/S105-chi6-ranks-8-9-replay.py')

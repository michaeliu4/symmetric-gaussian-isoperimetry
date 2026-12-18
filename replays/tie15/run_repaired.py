from pathlib import Path
import subprocess,time,json
here=Path(__file__).parent
jobs=['V219.py','V222b.py','V225b.py','V222a.py','V225a.py']
for name in jobs:
    start=time.time()
    with (here/(name+'.repaired.out')).open('w') as out:
        done=subprocess.run(['python3','-u',str(here/name)],stdout=out,stderr=subprocess.STDOUT)
    rec={'name':name,'exit':done.returncode,'seconds':time.time()-start}
    with (here/'repaired-status.jsonl').open('a') as out:out.write(json.dumps(rec)+'\n')
    print(rec,flush=True)

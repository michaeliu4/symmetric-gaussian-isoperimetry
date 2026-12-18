from pathlib import Path
import subprocess,time,json
here=Path(__file__).parent
jobs=['S99b-independent-endpoints.js','S98zzzy-independent-endpoints.js','R215.js','V225b.py','S98zzzq.py','S98zzzs.py','S98zzzu.py','S98zzzw.py','V219.py','V222b.py','V222a.py','V225a.py']
for name in jobs:
    start=time.time()
    with (here/(name+'.replay.out')).open('w') as out:
        done=subprocess.run(['node' if name.endswith('.js') else 'python3','-u',str(here/name)] if name.endswith('.py') else ['node',str(here/name)],stdout=out,stderr=subprocess.STDOUT)
    rec={'name':name,'exit':done.returncode,'seconds':time.time()-start}
    with (here/'serial-status.jsonl').open('a') as out:out.write(json.dumps(rec)+'\n')
    print(rec,flush=True)

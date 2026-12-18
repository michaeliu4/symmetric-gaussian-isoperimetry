from pathlib import Path
import subprocess,json,time,concurrent.futures,threading
root=Path(__file__).resolve().parent
jobs=[];completed={};lock=threading.Lock()
for table,exe,count in [('R202-low.out','R201',167),('R202.out','R202',99)]:
    path=root/(table+'.replay.jsonl')
    if path.exists():
        for line in path.read_text().splitlines():
            x=json.loads(line)
            if x['exit']==0:completed[table,x['index']]=x
    raw=[line for line in (root/table).read_text().splitlines() if line.strip()];assert len(raw)==2*count
    for i in range(count):
        args=raw[2*i].split();args=args[1:] if args[0].startswith('./') else args
        if (table,i+1) not in completed:jobs.append((table,exe,i+1,args,raw[2*i+1]))
def run(job):
    table,exe,index,args,old=job;t=time.monotonic()
    p=subprocess.run([str(root/exe),*args],capture_output=True,text=True)
    x=dict(table=table,index=index,args=args,exit=p.returncode,seconds=time.monotonic()-t,stdout=p.stdout,stderr=p.stderr)
    with lock:
        with (root/(table+'.replay.jsonl')).open('a') as f:f.write(json.dumps(x)+'\n')
    assert p.returncode==0,x
    assert p.stdout.split()[0]=='1'
    return x
print('Resuming',len(jobs),'uncompleted rows, preserving',len(completed),'completed rows; three workers.',flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
    for future in concurrent.futures.as_completed([ex.submit(run,j) for j in jobs]):
        x=future.result();completed[x['table'],x['index']]=x
        if len(completed)%10==0:print('Completed',len(completed),'of266',flush=True)
for table,count in [('R202-low.out',167),('R202.out',99)]:
    raw=[line for line in (root/table).read_text().splitlines() if line.strip()];agg=[0,0,0,0];matches=0
    for i in range(count):
        x=completed[table,i+1];got=x['stdout'].split();expected=raw[2*i+1].split()
        assert x['exit']==0 and got[0]=='1'
        agg[0]+=int(got[1]);agg[1]+=int(got[2]);agg[2]+=int(got[3]);agg[3]=max(agg[3],int(got[4]))
        matches+=got[:5]==expected[:5]
    print(json.dumps(dict(table=table,rows=count,aggregate=agg,exact_first_five_matches=matches)),flush=True)

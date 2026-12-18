import pathlib,subprocess,os,time,json,hashlib
p=pathlib.Path(__file__).resolve().parent
status=json.loads((p/'status.json').read_text())
assert len(status)==37 and all(x['exit']==0 for x in status),(len(status),status[-1])
sha=hashlib.sha256((p/'independent.py').read_bytes()).hexdigest();start=time.time()
with (p/'independent.replay').open('w') as out:
    c=subprocess.run(['python3','independent.py'],cwd=p,stdout=out,stderr=subprocess.STDOUT)
assert sha==hashlib.sha256((p/'independent.py').read_bytes()).hexdigest()
print(json.dumps({'independent_exit':c.returncode,'seconds':time.time()-start,'sha256':sha}),flush=True)
assert c.returncode==0
summaries={}
for name in ['B196-pure','B196-mixed','B201-pure']:
    rows=[x.split() for x in (p/(name+'.replay')).read_text().splitlines() if x.startswith('PASS')]
    old=[x.split() for x in (p/(name+'.out')).read_text().splitlines() if x.startswith('PASS')]
    summaries[name]={'seeds':len(rows),'visits':sum(int(x[3]) for x in rows),'max_depth':max(int(x[6]) for x in rows),'matches_archived_nonclock_fields':[x[:-1] for x in rows]==[x[:-1] for x in old]}
for name in ['B201-high','B203-high-small']:
    rows=[x.split() for x in (p/(name+'.replay')).read_text().splitlines() if x.strip()]
    old=[x.split() for x in (p/(name+'.out')).read_text().splitlines() if x.strip()]
    summaries[name]={'seeds':len(rows),'visits':sum(int(x[2]) for x in rows),'max_depth':max(int(x[4]) for x in rows),'matches_archived_nonclock_fields':[x[:-1] for x in rows]==[x[:-1] for x in old]}
for name in ['B201-seam','B203-seam']:
    rows=[]
    for line in (p/(name+'.args')).read_text().splitlines():
        if not line.strip():continue
        choice=line.split()[0];r=(p/(name+'-'+choice+'.replay')).read_text().splitlines()[-1].split();assert r[0]=='1';rows.append(r)
    old=[x.split() for x in (p/(name+'.out')).read_text().splitlines() if x.startswith('1 ')]
    summaries[name]={'seeds':len(rows),'visits':sum(int(x[1]) for x in rows),'max_depth':max(int(x[4]) for x in rows),'matches_archived_nonclock_fields':[x[:-1] for x in rows]==[x[:-1] for x in old]}
(p/'summary.json').write_text(json.dumps(summaries,indent=2)+'\n')
print(json.dumps(summaries,indent=2),flush=True)

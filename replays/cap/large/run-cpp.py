from pathlib import Path
import subprocess,time,json,re
root=Path(__file__).resolve().parent;src=root.parents[2]/'src'
compiler='c++'
for name in ['T208','T209','T210','R201','R202','B200-finite','B200-tail']:
    source=src/(name+'.cpp');owned=root/(name+'.cpp');owned.write_bytes(source.read_bytes())
    t=time.monotonic();r=subprocess.run([compiler,'-std=c++20','-O3','-ffp-contract=off','-I'+str(root/'shim'),str(owned),'-o',str(root/name)],capture_output=True,text=True)
    (root/(name+'.compile.log')).write_text(r.stdout+r.stderr)
    assert r.returncode==0,(name,r.stderr)
    print('compiled',name,flush=True)
# Separate programs from archived output tables. Preserve exact argument strings.
for name,args in [('T208',['0','5']),('T209',['0','5']),('T210',['0','5'])]:
    t=time.monotonic();r=subprocess.run([str(root/name),*args],capture_output=True,text=True)
    (root/(name+'.replay.out')).write_text(r.stdout);(root/(name+'.replay.err')).write_text(r.stderr)
    print(json.dumps(dict(program=name,arguments=args,exit=r.returncode,seconds=time.monotonic()-t)),flush=True)
    assert r.returncode==0,name
for table,exe,expected in [('R202-low.out','R201',167),('R202.out','R202',99)]:
    lines=(root/table).read_text().splitlines(); commands=[]
    for i,line in enumerate(lines):
        if i%2==0 and line.strip():
            args=line.split(); args=args[1:] if args[0].startswith('./') else args
            commands.append((args,lines[i+1]))
    assert len(commands)==expected,(table,len(commands))
    aggregate=[0,0,0,0];matched=0
    for index,(args,archived) in enumerate(commands,1):
        t=time.monotonic();r=subprocess.run([str(root/exe),*args],capture_output=True,text=True)
        entry=dict(table=table,index=index,args=args,exit=r.returncode,seconds=time.monotonic()-t,stdout=r.stdout,stderr=r.stderr)
        with (root/(table+'.replay.jsonl')).open('a') as f:f.write(json.dumps(entry)+'\n')
        assert r.returncode==0,entry
        got=r.stdout.split();old=archived.split()
        assert got[0]=='1',entry
        if got[:5]==old[:5]:matched+=1
        aggregate[0]+=int(got[1]);aggregate[1]+=int(got[2]);aggregate[2]+=int(got[3]);aggregate[3]=max(aggregate[3],int(got[4]))
        if index%10==0 or index==expected:print(table,index,expected,'counts',aggregate,'matches',matched,flush=True)
    print(json.dumps(dict(table=table,count=expected,aggregate=aggregate,matched=matched)),flush=True)

import pathlib,subprocess,time,json,hashlib,shlex,os
base=pathlib.Path(__file__).resolve().parent
results=[]
def run(label,args,stdin=None):
    t=time.time()
    with (base/(label+'.replay')).open('w') as out:
        with (base/stdin).open('r') if stdin else open(os.devnull) as inp:
            p=subprocess.run(args,cwd=base,stdin=inp,stdout=out,stderr=subprocess.STDOUT,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
    r={'label':label,'command':args,'stdin':stdin,'exit':p.returncode,'seconds':time.time()-t}
    results.append(r);print(json.dumps(r),flush=True)
    (base/'status.json').write_text(json.dumps(results,indent=2)+'\n')
    return p.returncode==0
names=['B196-pure','B196-mixed','B201-pure','B201-high','B201-seam','B203-high','B203-seam']
for name in names:
    assert run(name+'-compile',['c++','-std=c++20','-O3','-ffp-contract=off','-Ishim',name+'.cpp','-o',name])
for name in ['B196-pure','B196-mixed','B201-pure']:
    assert run(name+'-radial',['python3',name+'.py'])
    assert run(name,['./'+name,'-1','3000000','35'],name+'-radial.replay')
assert run('B201-high',['./B201-high','0','0'])
assert run('B203-high-small',['./B203-high','0','5'])
for name in ['B201-seam','B203-seam']:
    for row in (base/(name+'.args')).read_text().splitlines():
        if row.strip():
            args=shlex.split(row);assert run(name+'-'+args[0],['./'+name,*args])
manifest={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in base.iterdir() if f.suffix in ['.py','.cpp','.args','.replay']}
(base/'hashes.json').write_text(json.dumps(manifest,indent=2)+'\n')

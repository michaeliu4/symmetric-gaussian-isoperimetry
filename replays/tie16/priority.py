import os,subprocess,sys,pathlib,json,time,signal
root=pathlib.Path(__file__).resolve().parent;src=root.parent.parent/'src'
files=['R194a.cpp','B189-mean.py','B204-high2.py','B204-low2.py','G246-replay.py','R292.py','R292C.py','S98zzzb-exact.py','V188-exact.py','V189-exact.py','S98zzzc-exact.py','V191-exact.py','degree_checks.py']
for name in files:
 p=root/name
 if not p.exists():p.write_bytes((src/name).read_bytes())
 args=[sys.executable,'-u',name];start=time.monotonic()
 if name=='G246-replay.py':(root/'G243-data.md').write_bytes((src/'G243-data.md').read_bytes());args+=['G243-data.md']
 if name=='R292.py':(root/'R290-data.md').write_bytes((src/'R290-data.md').read_bytes());args+=['R290-data.md']
 with (root/(p.stem+'.replay.out')).open('w') as out,(root/(p.stem+'.replay.err')).open('w') as err:
  if name.endswith('.cpp'):
   subprocess.run(['c++','-std=c++20','-O3',name,'-o',p.stem],cwd=root,check=True,stdout=out,stderr=err);args=['./'+p.stem]
  r=subprocess.run(args,cwd=root,stdout=out,stderr=err,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
 print(json.dumps({'file':name,'exit':r.returncode,'seconds':time.monotonic()-start}),flush=True)
 if r.returncode==0:(root/(p.stem+'.passed')).touch()

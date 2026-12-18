import os,time,pathlib,subprocess,json,sys
root=pathlib.Path(__file__).resolve().parent
files=['R194a.cpp','G246-replay.py','R292.py','R292C.py']+[f'S98zzz{v}-exact.py' for v in 'bcdefghijkl']+[f'V{v}-exact.py' for v in [188,189,191,193,195,197,199,201,203,205,207]]
files += ['B189-mean.py','B204-high2.py','B204-low2.py']
src=root.parent.parent/'src'
for name in files:
 p=root/name
 if (root/(p.stem+".passed")).exists():
  print(json.dumps({"file":name,"skipped":"priority replay passed"}),flush=True); continue
 if not p.exists():p.write_bytes((src/name).read_bytes())
 start=time.monotonic()
 with (root/(p.stem+'.replay.out')).open('w') as out,(root/(p.stem+'.replay.err')).open('w') as err:
  args=[sys.executable,'-u',name]
  if name=='G246-replay.py':
   (root/'G243-data.md').write_bytes((src/'G243-data.md').read_bytes()); args+=['G243-data.md']
  if name=='R292.py':
   (root/'R290-data.md').write_bytes((src/'R290-data.md').read_bytes()); args+=['R290-data.md']
  if name.endswith('.cpp'):
   subprocess.run(['c++','-std=c++20','-O3',name,'-o',p.stem],cwd=root,check=True,stdout=out,stderr=err); args=['./'+p.stem]
  r=subprocess.run(args,cwd=root,stdout=out,stderr=err,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
 print(json.dumps({'file':name,'exit':r.returncode,'seconds':time.monotonic()-start}),flush=True)

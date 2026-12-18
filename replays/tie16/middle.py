import os,subprocess,sys,pathlib,json,time,signal
root=pathlib.Path(__file__).resolve().parent
files=[f'S98zzz{ch}-exact.py' for ch in 'defghijkl']+[f'V{n}-exact.py' for n in [193,195,197,199,201,203,205,207]]+['float_branch_diagnostic.py']
for name in files:
 p=root/name;start=time.monotonic()
 with (root/(p.stem+'.replay.out')).open('w') as out,(root/(p.stem+'.replay.err')).open('w') as err:
  r=subprocess.run([sys.executable,'-u',name],cwd=root,stdout=out,stderr=err,env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
 print(json.dumps({'file':name,'exit':r.returncode,'seconds':time.monotonic()-start}),flush=True)
 if r.returncode==0:(root/(p.stem+'.passed')).touch()

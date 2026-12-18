from pathlib import Path
import subprocess,sys,json,time
p=Path(__file__).resolve().parent
t=time.time()
r=subprocess.run([sys.executable,str(p/'G092-gmp.py')],capture_output=True,text=True,cwd=p)
(p/'G092-gmp.current.out').write_text(r.stdout+r.stderr)
assert r.returncode==0,(r.returncode,r.stderr)
assert r.stdout==(p/'G092-chi5-high-rank-replay.py.current.out').read_text()
(p/'gmp-validation.json').write_text(json.dumps({'file':'G092-gmp.py','exit':r.returncode,'seconds':time.time()-t,'all_six_original_rows_byte_identical':True})+'\n')
print('GMP exact backend: all six original G092 output rows byte-identical.',flush=True)

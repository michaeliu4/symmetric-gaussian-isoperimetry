"""Normalize exact polynomial fractions; validate at a natural one-CPU boundary."""
from pathlib import Path
import os,signal,subprocess,time,json,sys,resource,shutil,hashlib
p=Path(__file__).resolve().parent
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
start=time.time();cpu=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime
result=subprocess.run([sys.executable,str(p/'G092-gmp-normalized.py')],capture_output=True,text=True,cwd=p)
(p/'G092-gmp-normalized.current.out').write_text(result.stdout+result.stderr)
assert result.returncode==0,(result.returncode,result.stderr)
assert result.stdout==(p/'G092-chi5-high-rank-replay.py.current.out').read_text()
record={'file':'G092-gmp-normalized.py','exit':result.returncode,'seconds':time.time()-start,'cpu_seconds':resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime-cpu,'all_six_original_rows_byte_identical':True}
(p/'gmp-normalized-validation.json').write_text(json.dumps(record)+'\n')
print(record,flush=True)
(p/'gmp-unreduced').mkdir(exist_ok=True)
patches=[]
for name in json.loads((p/'queue.json').read_text())[8:]:
    f=p/name;s=f.read_text();shutil.copy2(f,p/'gmp-unreduced'/name)
    s=s.replace('from gmpy2 import mpq as F, mpz','from gmpy2 import mpq as F, mpz, gcd as gmp_gcd')
    s=s.replace('def __init__(self,a,n=1):self.a=np.array([mpz(v) for v in a],dtype=object);self.n=mpz(n)','def __init__(self,a,n=1):\n  a=list(map(mpz,a));n=mpz(n);g=gmp_gcd(n,*a);self.a=np.array([v//g for v in a],dtype=object);self.n=n//g')
    f.write_text(s);patches.append({'file':name,'sha256':hashlib.sha256(s.encode()).hexdigest()})
(p/'normalized-manifest.json').write_text(json.dumps(patches,indent=2)+'\n')
print('Remaining exact GMP programs normalized; original six-row match passed.',flush=True)

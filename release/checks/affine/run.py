"""Reproducible Linux driver. One process per root box (two Q32 grid exceptions)."""
import json,os,sys,subprocess,time,platform,threading,re,math
from pathlib import Path
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor,as_completed
if not __debug__:raise RuntimeError("do not use -O")
out=Path(sys.argv[1])
out.mkdir(exist_ok=True)
jobs=json.loads(Path('inputs/jobs.json').read_bytes())
g={'T203','T205'}
def digest(path):return sha256(path.read_bytes()).hexdigest()
sources=list(Path('inputs').glob('*.cpp'))+list(map(Path,('directed.hpp','psd.hpp','monitor.hpp','inputs/jobs.json')))
flags='-std=c++20 -O3 -fno-fast-math -ffp-contract=off -frounding-math -ftrapping-math -I.'.split()
environment=dict(machine=platform.machine(),kernel=platform.release(),system=platform.system(),python=platform.python_version(),
  gpp=subprocess.check_output(['g++','--version'],text=True),flags=flags,
  inputs={str(p):digest(p) for p in sorted(sources)})
env=out/'environment.json'
if env.exists():assert json.loads(env.read_text())==environment
else:env.write_text(json.dumps(environment,indent=2)+'\n')
results=out/'receipts.jsonl'
done={}
if results.exists():
    for r in map(json.loads,results.read_text().splitlines()):
        assert r['id'] not in done and not r['status']
        done[r['id']]=r
assert len({j['id'] for j in jobs})==len(jobs)
for j in jobs:
    if j['id'] in done: assert all(done[j['id']][k]==v for k,v in j.items())
compiled={}
def compile_one(n):
    path=out/n
    t0=time.monotonic()
    f=flags+(['-fsanitize=signed-integer-overflow,float-cast-overflow','-fno-sanitize-recover=all'] if n in g else [])
    subprocess.run(['g++',*f,'inputs/'+n+'.cpp','-o',path],check=True)
    tests={}
    for tag in ('invalid','divide','overflow','underflow'):
        r=subprocess.run([path],env=dict(os.environ,DIRECTED_SELFTEST=tag),capture_output=True)
        assert r.returncode==99,(n,tag,r)
        tests[tag]=r.returncode
    compiled[n]=digest(path)
    print('built',n,round(time.monotonic()-t0,2),flush=True)
    return dict(program=n,flags=f,seconds=time.monotonic()-t0,binary=compiled[n],selftest=tests)
def run(j):
    t0=time.monotonic()
    name=j['program']
    r=subprocess.run([out/name,*j['args']],capture_output=True,text=True)
    entry=dict(**j,status=r.returncode,seconds=round(time.monotonic()-t0,6),binary=compiled[name],
        stdout=r.stdout,monitor=r.stderr.strip())
    ok=r.returncode==0 and entry['monitor'].startswith('nearest gradual flags=0')
    ok=ok and (name in g or r.stdout.startswith('1 '))
    if not ok:
        with (out/'failures.jsonl').open('a') as f:f.write(json.dumps(entry)+'\n')
        raise RuntimeError(entry)
    return entry
def record(entry):
    with results.open('a') as f:f.write(json.dumps(entry)+'\n')
    done[entry['id']]=entry
    if len(done)%10==0 or entry['seconds']>8:
        print('done',len(done),entry['id'],entry['seconds'],flush=True)
if __name__=='__main__':
    prefix='T201c R201 R202 T199b R199 T199 T200 R200 T204 T206 T203 T205'.split()
    names=prefix+sorted({j['program'] for j in jobs}-set(prefix))
    priority=['T201c:65','T201c:55','T201c:66','T201c:56','LARGE16:T201c-pilot','R202:1']
    def key(j):
        return (priority.index(j['id']) if j['id'] in priority else 6,names.index(j['program']))
    todo=sorted([j for j in jobs if j['id'] not in done],key=key)
    names=[n for n in names if any(j['program']==n for j in todo)]
    print('todo',len(todo),names,flush=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        active={};waiting={j['id']:j for j in todo}
        compiling=set();compiled_names=set()
        while names or waiting or active:
            while len(active)<3:
                w=next((j for j in waiting.values() if j['program'] in compiled_names),None)
                if names and (w is None or (not compiling and len(names)>0 and w['id'] not in priority)):
                    n=names.pop(0);compiling.add(n);active[pool.submit(compile_one,n)]=n
                elif w is not None:
                    del waiting[w['id']];active[pool.submit(run,w)]=None
                else:break
            fut=next(as_completed(active));n=active.pop(fut)
            if n:
                with (out/'build.jsonl').open('a') as f:f.write(json.dumps(fut.result())+'\n')
                compiled_names.add(n);compiling.remove(n)
            else:record(fut.result())
    assert len(done)==len(jobs)
    print('completed',len(done),flush=True)

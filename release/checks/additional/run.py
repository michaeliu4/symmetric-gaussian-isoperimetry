#!/usr/bin/env python3
"""One process at a time. Compile, instrument and check all non-affine C++ signs."""
from repair import ROOT, HERE, TARGETS, OLD, NEW, digest
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import sys,os,re,platform,tempfile,subprocess,time,json,gzip
if not __debug__:raise RuntimeError("Run with assertions enabled")
FLAGS='-std=c++20 -O2 -fno-fast-math -ffp-contract=off -ftrapping-math -frounding-math -fsanitize=signed-integer-overflow,float-cast-overflow -fno-sanitize-recover=all'.split()
BINARY=('B196-pure','B196-mixed','B201-pure')
SPLIT={'T202':range(26),'B200-finite':range(26,28),'B200-tail':range(8)}
GRID={'T208':(6,[5,6]),'T209':(6,[5,6,7]),'T210':(6,[5,6]),
      'B201-high':(5,[0,1,2,3,5,6]),'B203-high':(10,[5,6]),
      'T203':(5,[0,1,2,3,5,6]),'T205':(13,[0,1,2,3,5,6])}
NAMES=(*TARGETS,*SPLIT,'R194a',*BINARY,'B203-high','T205','B201-high','T203')
def changed(s,a,b,count=1):
    assert s.count(a)==count,(a,s.count(a))
    return s.replace(a,b)

def prepare(name):
    raw=(ROOT/'src'/(name+'.cpp')).read_text()
    t=raw
    if name in TARGETS:
        t=changed(t,OLD,NEW)
        assert t==(HERE/'corrected'/(name+'.cpp')).read_text()
    if name in GRID or name in SPLIT:
        t=changed(t,'I(min(','narrow(min(')
        t=changed(t,'I((max(','narrow((max(')
        t=changed(t,'I((LQ(N)*N','narrow((LQ(N)*N',2)
        t=changed(t,'auto w=N*k;', 'decimal(v,k);auto w=N*k;')
        t=changed(t,'if(!x)return 0;', 'assert(x>=0 && ((k==7&&n==10)||(k==91&&n==50)));if(!x)return 0;')
        t=changed(t,'return cache[key]=', 'if(fprintf(powers,"%lld %d %d %lld %lld\\n",x,k,n,max(I(0),y-d),y+d)<0)abort();return cache[key]=')
        if name in GRID:
            t=changed(t,'return margin.a>0;','return positive(margin.a);')
            t=changed(t,'X[k].a=Y[k].b=mid;', 'assert(X[k].a<mid && mid<X[k].b);X[k].a=Y[k].b=mid;')
        else:
            t=changed(t,'if(val.a<=0)','if(!positive(val.a))',2 if name=='B200-tail' else 1)
    elif name in BINARY:
        t=changed(t,'r[k]->l=p[k]->h=mid;', 'assert(p[k]->l<mid&&mid<p[k]->h);r[k]->l=p[k]->h=mid;')
        t=changed(t,'cin>>a>>b;', 'if(!(cin>>a>>b)||a>b||a<=-(1LL<<53)||b>=(1LL<<53))abort();')
    if 'int main()' in t:t=changed(t,'int main()','int execute(int,char**)')
    else:t=changed(t,'int main(','int execute(')
    assert t.rstrip().endswith('}')
    t='#include "safety.hpp"\n'+t.rstrip()[:-1]+' return 0;\n}\n'
    return t

def expected(name):
    a=ROOT/'replays'
    if name in BINARY or name.startswith(('B201','B203')):
        return a/'tie14/joins'/('B203-high-small.out' if name=='B203-high' else name+'.out')
    if name in TARGETS:return a/'cap/large'/(name+'.replay.out')
    if name=='R194a':return a/'tie16/R194a.replay.out'
    return a/'midhigh/large16'/(name+'.out')

def counts(name,s):
    raw=[row.split() for row in s.splitlines() if row.strip()]
    clock=name in BINARY or name in GRID
    n=7 if name in BINARY or name=='R194a' else 3 if name in SPLIT else 5
    assert all(len(row)==n+clock for row in raw)
    values=[r[:n] for r in raw]
    if name in BINARY:
        xx,tt={'B196-pure':(range(16,-1,-1),11),'B196-mixed':(range(13,-1,-1),7),'B201-pure':(range(16,11,-1),11)}[name]
        assert all(v[0]=='PASS' for v in values)
        assert [(int(r[1]),int(r[2])) for r in values]==list(product(xx,range(tt-1,-1,-1)))
        ix,dep=3,6
    elif name in GRID:
        m,indices=GRID[name]
        assert [(int(r[0]),int(r[1])) for r in values]==list(product(range(m),indices))
        ix,dep=2,4
    elif name in SPLIT:
        assert [int(r[0]) for r in values]==list(SPLIT[name])
        ix,dep=1,2
    else:
        assert [int(r[0]) for r in values]==list(range(4,-2,-1))
        assert all(int(r[1])==2*sum(map(int,r[3:6]))-1 and int(r[-1])>10000 for r in values)
        ix,dep=1,2
    old=[row.split()[:n] for row in expected(name).read_text().splitlines() if row.strip()]
    mismatch=sum(a!=b for a,b in zip(values,old))
    assert len(values)==len(old) and (name in TARGETS or not mismatch)
    return dict(records=len(values),visits=sum(int(r[ix]) for r in values),
                max_depth=max(int(r[dep]) for r in values),different_from_historical=mismatch)

def verify_powers(data):
    N=1<<32
    for x,lo,hi in [('1.015',4412940360,4412940361),('1.18',5804771309,5804771310)]:
        assert F(lo,N)**50<F(x)**91<F(hi,N)**50
    seen=set()
    for line in data.splitlines():
        x,k,n,a,b=map(int,line.split())
        assert (k,n) in ((91,50),(7,10)) and x>0 and 0<=a<=b and (x,n) not in seen
        assert a**n*N**k<=x**k*N**n<=b**n*N**k
        seen.add((x,n))
    return len(seen)

def args(name):
    if name in BINARY:return ['-1','3000000','35']
    if name in GRID:return ['0',str(GRID[name][1][0])]
    return []

def run(name,out,work):
    start=time.monotonic()
    s=prepare(name)
    (work/'audit.cpp').write_text(s)
    compiler='/usr/bin/c++' if platform.system()=='Darwin' else 'g++'
    shim=['-I'+str(ROOT/'replays/tie14/joins/shim')] if platform.system()=='Darwin' else []
    cmd=[compiler,*FLAGS,*shim,'-I'+str(HERE),'-I'+str(ROOT/'replays/guard'),'audit.cpp','-o','audit']
    subprocess.run(cmd,cwd=work,check=True)
    for fault,rc in [('round',86),('underflow',87),('invalid',86),('divide',86),('overflow',86)]:
        probe=subprocess.run(['./audit'],env={**os.environ,'SELFTEST':fault},capture_output=True,cwd=work)
        assert probe.returncode==rc,(fault,probe)
    data=(HERE/'tables'/(name+'.dat')).read_bytes() if name in BINARY else b''
    p=subprocess.run(['./audit',*args(name)],input=data,cwd=work,capture_output=True)
    if p.returncode:
        print(p.stdout[-400:],p.stderr[-800:],flush=True)
        raise RuntimeError((name,p.returncode))
    err=p.stderr.decode()
    assert err.endswith('AFFINE_GUARD {"environment_ok":true,"invalid":false,"division_by_zero":false,"overflow":false,"certificate_exit":0}\n'),err
    report=counts(name,p.stdout.decode())
    (out/(name+'.out')).write_bytes(p.stdout)
    power=(work/'powers.txt').read_bytes()
    npower=verify_powers(power)
    if name in GRID or name in SPLIT:
        assert (npower==0)==(name=="T205") # T205 uses only the arm below radius one
        (out/(name+'.powers.gz')).write_bytes(gzip.compress(power,mtime=0))
        m=re.match(r'positive=(\d+) min=(\d+)\n',err)
        assert m
        report.update(positive_signs=int(m[1]),smallest_positive_q32=int(m[2]))
    report.update(program=name,args=args(name),power_tests=npower,guard=err.strip(),faults_rejected=5,
                  source_sha256=digest((ROOT/'src'/(name+'.cpp')).read_bytes()),instrumented_sha256=digest(s.encode()),
                  executable_sha256=digest((work/'audit').read_bytes()),output_sha256=digest(p.stdout),
                  stdin_sha256=digest(data),power_sha256=digest(power),seconds=round(time.monotonic()-start,3))
    print(name,report['records'],report['visits'],report['max_depth'],npower,report['seconds'],flush=True)
    (out/(name+'.json')).write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':
    out=Path(sys.argv[1]).resolve()
    out.mkdir(exist_ok=True)
    desc=dict(machine=platform.platform(),compiler=subprocess.check_output(['/usr/bin/c++' if platform.system()=='Darwin' else 'g++','--version'],text=True).splitlines()[0],
              flags=FLAGS,monitor_sha256=digest((HERE/'safety.hpp').read_bytes()),
              environment_sha256=digest((ROOT/'replays/guard/environment.hpp').read_bytes()))
    if platform.system()=='Darwin':desc['shim_sha256']=digest((ROOT/'replays/tie14/joins/shim/bits/stdc++.h').read_bytes())
    if (out/'environment.json').exists():assert json.loads((out/'environment.json').read_text())==desc
    else:(out/'environment.json').write_text(json.dumps(desc,indent=2)+'\n')
    requested=sys.argv[2:] or NAMES
    assert len(requested)==len(set(requested)) and all(n in NAMES for n in requested)
    with tempfile.TemporaryDirectory(dir=os.environ.get("CHECK_SCRATCH",str(out))) as wd:
        for name in requested:
            run(name,out,Path(wd))

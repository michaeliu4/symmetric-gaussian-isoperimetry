"""Validate the additional guarded Q32 reports against the grid domains and exact powers."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import gzip,json,sys,re
if not __debug__:
    raise SystemExit("Assertions required")
here=Path(__file__).resolve().parent
extra=here.parent/'additional'
results=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else extra/'results-macos'
original=json.loads((here.parent/'affine'/'inputs'/'original.json').read_bytes())
env=json.loads((results/'environment.json').read_bytes())
def digest(b):
    return sha256(b).hexdigest()
assert env['monitor_sha256']==digest((extra/'safety.hpp').read_bytes())
guard=here.parents[2]/'replays/guard/environment.hpp'
if guard.is_file():assert env['environment_sha256']==digest(guard.read_bytes())
shim=here.parents[2]/'replays/tie14/joins/shim/bits/stdc++.h'
if 'shim_sha256' in env and shim.is_file(): assert env['shim_sha256']==digest(shim.read_bytes())
print(env['machine'],env['compiler'])
assert '-fsanitize=signed-integer-overflow,float-cast-overflow' in env['flags']
assert '-fno-sanitize-recover=all' in env['flags']
assert '-fno-fast-math' in env['flags'] and '-ffp-contract=off' in env['flags']
N=2**32
for name,rows in [('T203',5),('T205',13)]:
    report=json.loads((results/(name+'.json')).read_bytes())
    assert report['program']==name and report['args']==['0','0']
    assert report['source_sha256']==original[name]
    # Rebuild the independent guard over the unmodified source text. The
    # adjusted T203/T205 source in affine/inputs has a different wrapper.
    source=here.parents[2]/'src'/(name+'.cpp')
    if source.is_file():
        body=source.read_text()
        assert digest(body.encode())==original[name]
        body=body.replace('I(min(', 'narrow(min(').replace('I((max(', 'narrow((max(')
        body=body.replace('I((LQ(N)*N','narrow((LQ(N)*N')
        assert body.count('narrow(')==4
        body=body.replace('auto w=N*k;','decimal(v,k);auto w=N*k;')
        body=body.replace('if(!x)return 0;', 'assert(x>=0 && ((k==7&&n==10)||(k==91&&n==50)));if(!x)return 0;')
        body=body.replace('return cache[key]=',r'if(fprintf(powers,"%lld %d %d %lld %lld\n",x,k,n,max(I(0),y-d),y+d)<0)abort();return cache[key]=')
        body=body.replace('return margin.a>0;','return positive(margin.a);')
        body=body.replace('X[k].a=Y[k].b=mid;', 'assert(X[k].a<mid && mid<X[k].b);X[k].a=Y[k].b=mid;')
        body=body.replace('int main(','int execute(')
        body='#include "safety.hpp"\n'+body.rstrip()[:-1]+' return 0;\n}\n'
        assert digest(body.encode())==report['instrumented_sha256']
        literals=re.findall(r'(?<![\w.])(?:\d+\.\d*|\.\d+)(?:e[-+]?\d+)?',body)
        assert all((F(lit)*10**8).denominator==1 and F(lit)<=10 for lit in literals)

    assert report['faults_rejected']==5
    assert report['different_from_historical']==0
    msg,info=report['guard'].splitlines()
    assert msg=='positive=%d min=%d'%(report['positive_signs'],report['smallest_positive_q32'])
    assert report['smallest_positive_q32']>0
    assert json.loads(info.removeprefix('AFFINE_GUARD '))==dict(environment_ok=True,
        invalid=False,division_by_zero=False,overflow=False,certificate_exit=0)
    output=(results/(name+'.out')).read_bytes()
    assert digest(output)==report['output_sha256']
    lines=[tuple(map(int,s.split()[:5])) for s in output.splitlines() if s.strip()]
    assert report['records']==len(lines)
    assert [(i,t) for i,t,*_ in lines]==list(product(range(rows),(0,1,2,3,5,6)))
    historical=here.parents[2]/'replays/midhigh/large16'/(name+'.out')
    if historical.is_file():
        assert [tuple(map(int,s.split())) for s in historical.read_bytes().splitlines() if s.strip()]==lines
    total=roots=leaves=empty=depth=0
    for i,t,n,k,d in lines:
        r=14 if name=='T205' and t<4 else 7
        assert n>=r and (n-r)%2==0
        assert 0<=k<=(n+r)//2 and 0<=d<=60
        roots+=r
        total+=n
        leaves+=(n+r)//2
        empty+=k
        depth=max(depth,d)
    assert report['visits']==total and report['max_depth']==depth
    assert report['positive_signs']>=leaves-empty
    blob=gzip.decompress((results/(name+'.powers.gz')).read_bytes())
    assert digest(blob)==report['power_sha256']
    seen=set()
    for row in blob.splitlines():
        x,k,n,l,h=map(int,row.split())
        assert 0<x<=N+2 and 0<=l<=h and (k,n) in ((7,10),(91,50))
        assert (x,n) not in seen
        seen.add((x,n))
        assert F(l,N)**n<=F(x,N)**k<=F(h,N)**n
    assert len(seen)==report['power_tests']
    assert (name=='T205')==(not seen)
    print(name,dict(rows=len(lines),roots=roots,visits=total,empty=empty,leaves=leaves,
        positive_margins=report['positive_signs'],minimum_ticks=report['smallest_positive_q32'],
        powers=len(seen),depth=depth))
    print('Instrumented source',report['instrumented_sha256'])

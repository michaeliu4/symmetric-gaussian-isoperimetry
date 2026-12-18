"""Extract argument lists and generate auditable transformed C++ from the original sources."""
from pathlib import Path
from hashlib import sha256
import re,json,sys,shutil,collections
from fractions import Fraction as F
if not __debug__:raise RuntimeError("Do not use -O")
here=Path(__file__).resolve().parent
root=here.parents[2]
src=root/'src'
large=root/'replays/midhigh/large16'
cap=root/'replays/cap/large'
inputs=here/'inputs'
grid={'T203','T205'}
def get(p):
    return [x.split() for x in p.read_text().splitlines() if x.strip()]
def jobs():
    out=[]
    def series(n,name,cmd):
        assert len(cmd)==n
        for i,args in enumerate(cmd,1):
            out.append(dict(id=name+':'+str(i),program='R201' if name=='R202-low' else name,args=args))
    t=get(large/'T201c.args')
    assert t==get(large/'T201c.out')[::2]
    series(104,'T201c',t)
    rest=json.loads((large/'remaining-large-manifest.json').read_text())
    assert len(rest)==1465 and rest[0]['args']==t[64]
    for j in rest:
        out.append(dict(id=j['id'],program=j['program'].removesuffix('-large'),args=j['args']))
    for n,name in [(167,'R202-low'),(99,'R202')]:
        raw=get(cap/(name+'.out'))
        assert len(raw)==2*n
        series(n,name,[row[1:] if row[0].startswith('./') else row for row in raw[::2]])
    for n,name in [(8,'B201-seam'),(14,'B203-seam')]:
        series(n,name,get(large/(name+'.args')))
    assert len(out)==len(set(o['id'] for o in out))==1857
    for j in out:
        if j['program'] in grid: continue
        a=j['args'];assert len(a) in (11,12,17),a
        for x,y in zip(a[1:11:2],a[2:11:2]):
            assert abs(F(x))<3 and abs(F(y))<3 and F(x)<=F(y)
    return out
def generate(name,path):
    t=path.read_text()
    assert t.count('int main(')==1
    t=t.replace('int main(','int execute(')
    if name in grid:
        t=t.rstrip()[:-1]+' return 0;\n}\n'
        piece='I check64(LQ n){if(n<LLONG_MIN || n>LLONG_MAX)abort();return I(n);}\n'
        t=t.replace('struct R{',piece+'struct R{').replace('I(min(', 'check64(min(').replace('I((max(', 'check64((max(')
    else:
        common=t[t.index('struct A{'):t.index('struct V{')]
        assert sha256(common.encode()).hexdigest().startswith('8f942fa002846dcc'),(name,sha256(common.encode()).hexdigest())
        t=t.replace(common,'#define AFFINE_MONITOR 1\n#include "directed.hpp"\n')
        t,n=re.subn(r'inline bool psd\(M X\)\{.*?\n\}', '#include "psd.hpp"', t,flags=re.S)
        assert n==1
        t,n=re.subn(r'a\.lo\(\)>(?:\.24992|\.253421)\|\|a\.hi\(\)<\.139999',r'a.lo()>up(.21727)||a.hi()<down(.1431)',t)
        assert n==1
        t=re.sub(r'([A-Za-z]+)\.e\+=([.\de-]+);',r'\1.e=up(\1.e+up(\2));',t)
        assert '.e+=' not in t
        t=re.sub(r'\.hi\(\)<(\.\d+)',r'.hi()<down(\1)',t)
        t=re.sub(r'\.lo\(\)>(\d*\.\d+)',r'.lo()>up(\1)',t)
        t=t.replace('k0.hi()+1.','up(k0.hi()+1.)')
        t=t.replace('ar.hi()<=.18','ar.hi()<=down(.18)')
        t=t.replace('c.l[j]=b.u[j]=.5*(b.l[j]+b.u[j]);','c.l[j]=b.u[j]=.5*(b.l[j]+b.u[j]); if(!(b.l[j]<b.u[j] && c.l[j]<c.u[j]))abort();')
        assert t.count('c.l[j]<c.u[j]')==1
    return t+'\n#include "monitor.hpp"\n'
def main():
    inputs.mkdir(exist_ok=True)
    j=jobs()
    (inputs/'jobs.json').write_text(json.dumps(j,indent=1)+'\n')
    dig={}
    for name in sorted(set(x['program'] for x in j)):
        p=src/(name+'.cpp')
        dig[name]=sha256(p.read_bytes()).hexdigest()
        (inputs/p.name).write_text(generate(name,p))
    (inputs/'original.json').write_text(json.dumps(dig,indent=1)+'\n')
    print('Prepared',len(j),'jobs and',len(dig),'programs')
if __name__=='__main__':main()

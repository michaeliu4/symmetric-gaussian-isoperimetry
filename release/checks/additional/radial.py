#!/usr/bin/env python3
"""Regenerate three tables and independently check the Bernstein enclosures."""
import io, contextlib, runpy, json, os, sys
from pathlib import Path
from math import comb, lcm
from fractions import Fraction as F
from functools import lru_cache
from repair import ROOT, HERE, digest
for var in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:
    os.environ[var]='1'
import numpy, sympy

# Bernstein coefficient of w^i after substitution w=(u+vt)/(1+t).
# Numerator over (10^7)^i C(n,j), by the ordinary binomial product.
@lru_cache(None)
def monomial(i,n,u,v):
    return [sum(comb(i,k)*comb(n-i,j-k)*u**(i-k)*v**k for k in
                range(max(0,j-n+i),min(j,i)+1)) for j in range(n+1)]

def controls(poly,n,u,v):
    d=lcm(*(int(c.denominator) for c in poly.values()))
    den=d*10**(7*n)
    nums=[0]*(n+1)
    for (i,),c in poly.items():
        ci=int(c*d)*10**(7*(n-i))
        for j,m in enumerate(monomial(i,n,u,v)):
            nums[j]+=ci*m
    return nums,den

def check(name):
    source=ROOT/'src'/(name+'.py')
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf):
        ns=runpy.run_path(str(source))
    raw=buf.getvalue().encode()
    assert raw==(ROOT/'replays/tie14/joins'/(name+'-radial.replay')).read_bytes()
    rows=[list(map(F,r.split())) for r in raw.decode().splitlines()]
    assert len(rows)=={'B196-mixed':72,'B196-pure':36,'B201-pure':10}[name]
    assert all(len(row)==(38 if 'mixed' in name else 34) and
               all(q.denominator==1 and abs(q)<2**53 for q in row[2:]) for row in rows)
    q=ns['q']; nchecked=0; cursor=0
    for lo,hi in dict.fromkeys((r[0],r[1]) for r in rows):
        assert lo==({'B201-pure':F('1.14')}.get(name,F('1.32')) if cursor==0 else rows[cursor-1][1])
        u=0 if hi==100 else int(ns['wlo'](q(hi))*10**7)
        v=int(ns['wlo'](q(lo))*10**7)+1
        assert (u==0 if hi==100 else hi*u**10<=10**70) and lo*v**10>=10**70
        assert all(not lo<a<hi for a in map(F,['1.18','1.23','1.29','1.36','1.44','1.55','2.65','5']))
        for arm in ns['polys'](q(lo),q(hi),q(0)):
            n=max(int(p.degree()) for p in arm if p)
            d,d0=controls(arm[0],n,u,v)
            assert min(d)>0
            step=(n+1)//2 if lo<F('1.18') else n
            edges=list(range(0,n,step))+[n]
            for idx,p in enumerate(arm[1:]):
                a,b=controls(p,n,u,v)
                for seg,(i,j) in enumerate(zip(edges,edges[1:])):
                    l,r=rows[cursor+2*seg:cursor+2*seg+2]
                    assert l[:2]==r[:2]==[lo,hi]
                    ll,lh=map(int,l[2+2*idx:4+2*idx]); rl,rh=map(int,r[2+2*idx:4+2*idx])
                    for k in range(i,j+1):
                        target=a[k]*d0*10**9*(j-i)
                        den=b*d[k]
                        assert (ll*(j-k)+rl*(k-i))*den<=target<=(lh*(j-k)+rh*(k-i))*den
                        nchecked+=1
        cursor+=2*(len(edges)-1)
        monomial.cache_clear()
    assert cursor==len(rows) and rows[-1][1]==(F('1.32') if name=='B201-pure' else 100)
    (HERE/'tables'/(name+'.dat')).write_bytes(raw)
    return dict(rows=len(rows),control_tests=nchecked,sha256=digest(raw),generator_sha256=digest(source.read_bytes()))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions must be enabled')
    (HERE/'tables').mkdir(exist_ok=True)
    data=dict(python=sys.version,numpy=numpy.__version__,sympy=sympy.__version__)
    for name in ('B196-pure','B196-mixed','B201-pure'):
        data[name]=check(name)
        print(name,data[name],flush=True)
    (HERE/'tables'/'radial.json').write_text(json.dumps(data,indent=2)+'\n')

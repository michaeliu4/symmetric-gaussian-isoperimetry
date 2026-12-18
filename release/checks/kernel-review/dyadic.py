"""Compile the unaltered headers locally, compare test results as exact dyadics."""
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
from math import ldexp, nextafter, inf
from itertools import product
from collections import Counter
from random import Random
import os, sys, subprocess

if not __debug__:
    raise SystemExit("Assertions required")
here=Path(__file__).resolve().parent
rng=Random(20261217)
u=Q(1,2**53)
def xy(center,e,*coeff):
    return tuple(map(float,(center,e,*coeff,*([0]*(6-len(coeff))))))
def affine(m):
    c=ldexp(rng.choice([-1,1])*rng.randrange(2**51,2**52),m-52)
    e=ldexp(abs(c),rng.randrange(-47,-5))
    l=[ldexp(c*rng.uniform(-1,1),rng.randrange(-42,0)) for _ in range(6)]
    return xy(c,e,*l)
cases=[]
for v in [0.,-0.,1.,2.,0.5,sys.float_info.min,2*sys.float_info.min,
          nextafter(2*sys.float_info.min,0.),nextafter(2*sys.float_info.min,inf),
          nextafter(sys.float_info.max,0.),ldexp(1.,-1074),ldexp(1.,996)]:
    for sign in [1,-1]:
        cases.append(('out',sign*v))
for j in range(6):
    for l,h in [(-.1,.1),(.25082999999,.25342000001),(-2.**570,2.**571),
                (1.,nextafter(1.,inf)),(-1.,-1.),(2.**-450,2.**-449)]:
        cases.append(('box',l,h,j))
for i in range(256):
    x=affine(rng.randrange(-70,70))
    y=affine(rng.randrange(-70,70))
    cases.append(('ops',x,y))
    cases.append(('ops',x,xy(-x[0],x[1],*[-v for v in x[2:]])))
for i in [-90,-30,1,32,300]:
    for sign in [-1,1]:
        x=ldexp(sign,i)
        for rel in [0.,.01,.1,.899999999999,.9,.900000000001,1.,1.1]:
            cases.append(('ops',xy(x,2**-95,rel*x),xy(-x,2**-83,-.125*x)))
# Deliberately ill-conditioned or singular shears with a fixed determinant.
for i,d in product([0.,.125,-.5,2.,32.,4096.,2**24],[-1.,-.1,0.,2**-47,2**-32,.1,2.]):
    cases.append(('matrix',xy(i*i+d,2**-89),xy(i,2**-89),xy(1,2**-89)))
for i in range(88):
    c=affine(1)
    b=affine(0)
    a=affine(1)
    if i%2==0:
        c=xy(abs(c[0])+1,*c[1:])
        a=xy(abs(a[0])+1,*a[1:])
    cases.append(('matrix',a,b,c))

def encode(x):
    if isinstance(x,tuple):
        return ' '.join(encode(v) for v in x)
    if isinstance(x,float):return x.hex()
    return str(x)
def read(line):
    return tuple(Q(float.fromhex(s)) for s in line.split())
def check_enclosure(line,center,l,e):
    c0,e0,*other=read(line)
    stored,rad,lo,hi=other[:6],*other[6:]
    diff=abs(c0-center)+sum(abs(t-v) for t,v in zip(stored,l))
    assert e0>=e+diff,(line,float(e0),float(e+diff))
    assert rad>=e0+sum(map(abs,stored))
    assert lo<=c0-rad<=c0+rad<=hi
def corners(v):
    c,e,*l=v
    return [(a-e,a+e) for q in product((-1,1),repeat=6) for a in [c+sum(i*j for i,j in zip(l,q))]]

print('Compiler',subprocess.check_output([os.getenv('CXX','c++'),'--version'],text=True).splitlines()[0])
env={k:v for k,v in os.environ.items() if k!='DIRECTED_SELFTEST'}
with TemporaryDirectory(dir=here) as tmp:
    exe=Path(tmp)/'probe'
    command=[os.getenv('CXX','c++'),'-std=c++20','-O2','-fno-fast-math','-frounding-math',
            '-ftrapping-math','-ffp-contract=off','-I'+str(here.parent/'affine'),str(here/'probe.cpp'),'-o',str(exe)]
    subprocess.run(command,check=True,env=env)
    for v in ['nan','-nan','inf','-inf',sys.float_info.max.hex(),(-sys.float_info.max).hex()]:
        assert subprocess.run([exe,v],env=env,capture_output=True).returncode==88
    for tag in ('overflow','underflow','invalid','divide'):
        assert subprocess.run([exe],env=dict(env,DIRECTED_SELFTEST=tag),capture_output=True).returncode==99
    r=subprocess.run([exe],input=''.join(encode(z)+'\n' for z in cases),capture_output=True,text=True,env=env)
    assert r.returncode==0 and r.stderr.startswith('nearest gradual flags=0'),(r.returncode,r.stderr)
    print('Rejected 6 nonfinite/maximal arguments and all 4 injected exceptions.')
    results=iter(r.stdout.splitlines())

ct=Counter()
for name,*args in cases:
    ct[name]+=1
    if name=='out':
        x=Q(args[0])
        l,h=read(next(results))
        assert l<x<h
        if abs(x)>=2*sys.float_info.min:
            assert l==nextafter(float(x),-inf) and h==nextafter(float(x),inf)
    if name=='box':
        a,b=map(Q,args[:2])
        l=[0]*6
        l[args[2]]=(b-a)/2
        check_enclosure(next(results),(a+b)/2,l,0)
    if name=='ops':
        x,y=(tuple(map(Q,w)) for w in args)
        a,p,*v=x
        b,q,*w=y
        for sign in (1,-1):
            check_enclosure(next(results),a+sign*b,[r+sign*s for r,s in zip(v,w)],p+q)
        A=p+sum(map(abs,v))
        B=q+sum(map(abs,w))
        check_enclosure(next(results),a*b,[a*s+b*r for r,s in zip(v,w)],abs(a)*q+abs(b)*p+A*B)
        line=next(results)
        if line=='skip':
            assert A>abs(a)*Q('.89999999999')
            ct['reciprocal_reject']+=1
        else:
            assert A<=abs(a)*Q('.90')
            err=(p+A*A/(abs(a)-A))/(a*a)
            check_enclosure(line,1/a,[-r/(a*a) for r in v],err)
            ct['reciprocal_pass']+=1
    if name=='matrix':
        ok,det,cmin=read(next(results))
        if ok:
            assert det>0 and cmin>0
            ct['positive']+=1
            # All epsilon corners and worst independent remainder choices.
            for (a,_),(b0,b1),(c,_) in zip(*(corners(tuple(map(Q,v))) for v in args)):
                assert a>0 and c>=cmin and a*c-max(b0*b0,b1*b1)>=det
        else:
            ct['matrix_reject']+=1
assert not list(results)
print('Exact checks passed',dict(ct))

"""Independent fixed-point interval rederivation of R121 floors/R123 caps.
Only table DATA are read from the archived JS. No archived code is executed.
All decisions are integer/rational; floats below are display only.
"""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt, comb
import json, re
S=10**180
def ceildiv(a,b): return -((-a)//b)
def point(x):
    x=F(str(x)); return (x.numerator*S//x.denominator,ceildiv(x.numerator*S,x.denominator))
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def neg(a): return (-a[1],-a[0])
def sub(a,b): return add(a,neg(b))
def mul(a,b):
    v=[x*y for x in a for y in b]; return (min(v)//S,ceildiv(max(v),S))
def scale(a,q): return mul(a,point(q))
def sqrt(a):
    assert a[0]>=0
    return (isqrt(a[0]*S),isqrt(a[1]*S)+1)
def atan_inv(q):
    ans=(0,0)
    for k in range(170): ans=add(ans,point(F((-1)**k,(2*k+1)*q**(2*k+1))))
    tail=point(F(1,341*q**341))[1]
    return (ans[0]-tail,ans[1]+tail)
PI=sub(scale(atan_inv(5),16),scale(atan_inv(239),4))
SQ=sqrt(scale(PI,F(1,2)))
def exp_integral(x):
    # positive exp(x) and alternating integral int_0^1 exp(-x t^2)dt.
    term=point(1); ep=point(1); integ=point(1)
    for k in range(1,401):
        term=scale(term,x/k)
        ep=add(ep,term)
        integ=add(integ,scale(term,F((-1)**k,2*k+1)))
    nxt=scale(term,x/F(401))
    # x<=25; after index400 both absolute series ratios <1/2.
    assert x<=25
    ep=(ep[0],ep[1]+2*nxt[1])
    integ=(integ[0]-nxt[1],integ[1]+nxt[1])
    return ep,integ
def moments(n,b):
    b=F(str(b)); d=n-1; T=10**7
    # Upper root grid, determined by integer b-equation; binary search.
    lo,hi=0,8*T
    def ok(k): return F(k*k,T*T)-b*F(k,T)>=d
    while lo+1<hi:
        md=(lo+hi)//2
        if ok(md): hi=md
        else: lo=md
    r=F(hi,T)
    ep,integ=exp_integral(r*r/2)
    j=[mul(ep,sub(SQ,scale(integ,r)))]
    j.append(sub(point(1),scale(j[0],r)))
    for k in range(d+2): j.append(sub(scale(j[k],k+1),scale(j[k+1],r)))
    assert all(a>0 for a,b in j)
    I=point(0); Q=point(0)
    for k in range(d+1): I=add(I,scale(j[k],F(comb(d,k),1)/r**k))
    for k in range(d-5):
        for a,c in enumerate([135,630,1125,920,297]):
            Q=add(Q,scale(j[k+a+2],F(comb(d-6,k)*c,270)/r**(k+a)))
    return r,I,Q
source=Path('RANK-R121-123a-chi8-aperture-replay.js').read_text()
def data(name): return json.loads(re.search(r'const '+name+r'=(\[.*?\]);',source).group(1))
hazard=F(12804034,10**7); recip=point(1/hazard)
gaps=[]
for n,b,L in data('floors'):
    r,I,Q=moments(n,b)
    gap=I[0]-recip[1]
    assert gap>point(F(49,10**9))[1],(n,b,gap)
    gaps.append(gap)
print('Independent pressure floors:',len(gaps),'min reciprocal gap',min(gaps)/S)
r,I,Q=moments(48,F(2,7))
assert r==7 and I[0]>point(F(10**6,1279271))[1]
print('Independent n=48 edge bound: hazard <1.279271')
slacks=[];qmins=[]
for row in data('caps'):
    n,*caps=row
    for i,cap in enumerate(caps):
        if not cap: continue
        r,I,Q=moments(n,F(29+i,100))
        gap=sub(recip,I)
        assert gap[0]>0
        assert Q[0]>point(F(12106,100000))[1]
        C=add(point(3-F(n-1,1)/(r*r)),scale(gap,F(25,3)))
        slack=point(F(cap,1000))[0]-C[1]
        assert slack>point(F(4,10**6))[1],(n,i,slack)
        slacks.append(slack);qmins.append(Q[0])
print('Independent exterior caps:',len(slacks),'min slack',min(slacks)/S,'min Q',min(qmins)/S)

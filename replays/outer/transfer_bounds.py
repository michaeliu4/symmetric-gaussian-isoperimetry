"""Exact rational field-size and Fourier remainder checks for n9--14.
This checks selected stated analytic transfer inputs, not complete Q derivatives.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json
def data(name):
    s=Path(name).read_text();return json.loads(s.split('const data=',1)[1].split(';\nconst toolsPoly=',1)[0])
def df(n):
    v=1
    for k in range(n,0,-2):v*=k
    return v
assert F('18.2')**9*F('.00761')*df(37)/F(factorial(38)*2**38)<F('9.6e-26')
assert F('18.5')**10*df(37)/F(384*factorial(38)*2**38)<F('7e-25')
for n,den in [(11,945),(12,3840),(13,10395),(14,46080)]:
    c=F('.797885')/den if n%2 else F(1,den)
    moment43=2**21*F('.797885')*factorial(21)
    err=F('13.5')**n*c*moment43/F(factorial(43)*2**43)
    assert err<F('1e-28'),(n,err)
print('All six exact Fourier/Taylor error budgets passed')

def sums(poly,x):
    return sum(abs(v)*x**i for i,v in enumerate(poly))
def deriv(poly,x):
    return sum(i*abs(v)*x**(i-1) for i,v in enumerate(poly) if i)
all97=data('S097-chi8-ranks-11-14-independent.js')
for idx,(n,(row,a,c)) in enumerate(all97):
    a=[F(v,10**12) if isinstance(v,int) else F(int(v),10**12) for v in a]
    fields=[[F(0)]+a[:9],[F(0)]+a[9:16],a[16:23],a[23:29],a[29:35],a[35:41]]
    bound=[F(1200),F('1.3'),F('.8'),F(28),F('.22'),F('.16')]
    vals=[sums(p,F('3.1')) for p in fields]
    assert all(x<y for x,y in zip(vals,bound)),(idx,vals)
print('All nine S097 untapered coefficient-size bounds passed')

R=F('3.011659596728689179279355859120997148643030481633119034475603')
for idx,(row,a,c) in enumerate(data('V077-chi8-rank-9-independent.js')):
    h=F(str(row[1]));cap=F('18.2');eps=F('.001')
    a=[F(int(v),10**12) for v in a]
    c=[F(int(v),10**17) for v in c]
    for polynomial in [c[:16],c[16:32],c[32:43],c[43:55]]:
        assert sums(polynomial,F('2.87'))<2*10**6
        assert F('1.02')*deriv(polynomial,F('2.87'))<2*10**6
    fields=[[F(0)]+a[:9],[F(0)]+a[9:16],a[16:23],a[23:29],a[29:35],a[35:41]]
    maxima=[F(0)]*9
    l=h
    while l<cap:
        u=min(l+F('.05'),cap)
        # Covers the polydisk-induced perturbations in r,u,R with slack.
        ss=4*(max(abs(l-R),abs(u-R))+2*eps)/(l+3-eps)
        ee=(R+3+eps)/(l+3-eps)
        sp=4*(R+3+eps)/(l+3-eps)**2
        w=u-h+2*eps
        vals=[];drs=[]
        for p,k in zip(fields,[0,0,5,3,4,6]):
            v=sums(p,ss);dv=deriv(p,ss)
            vals.append(ee**k*v)
            drs.append(sp*(ee**k*dv+(F(k,4)*ee**(k-1)*v if k else 0)))
        f=[vals[i]+w*vals[i+3] for i in range(3)]
        f[1]+=(R+eps)**3*F('.03')*abs(a[16])/18
        dr=[drs[i]+vals[i+3]+w*drs[i+3] for i in range(3)]
        du=vals[3:]
        maxima=[max(x,y) for x,y in zip(maxima,f+dr+du)]
        l=u
    claimed=list(map(F,['1100','14','12','2500','32','32','43','.70','.57']))
    print('V077 row',idx,'field/r derivative/u derivative upper bounds',*[float(v) for v in maxima])
    assert all(x<y for x,y in zip(maxima,claimed)),(idx,maxima)
print('Both V077 field-size bounds verified on a conservative complex neighborhood')

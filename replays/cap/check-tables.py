"""Verify only the scalar tables on pp. 19, 37–38 of Zenodo 25314176.
Standard library, integer arithmetic for the Taylor bounds, no floating-point decisions.
"""
from fractions import Fraction as F
from functools import cache
from math import lcm, factorial, isqrt, prod

def atan_inv(d,n):
    return sum(F((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(n))

pi0=16*atan_inv(5,42)-4*atan_inv(239,43)
pi1=16*atan_inv(5,43)-4*atan_inv(239,42)
def sqrtdown(q):
    return F(isqrt(q.numerator*10**80//q.denominator),10**40)
s0=sqrtdown(2/pi1)
s1=sqrtdown(2/pi0)+F(1,10**40)
assert s1-s0==F(1,10**40)
assert F('.79788455')<s0<s1<F('.79788457')

@cache
def poly(k,n,cdf):
    factors=[factorial(i)*(k+2*i if cdf else 1) for i in range(n+1)]
    den=lcm(*factors)
    return den,[den//i for i in factors]

def bound(k,y,up,small=False,cdf=True):
    degree=(17 if small else 99)+int(up)
    if k%2==0: c=F(1)
    elif small: c=F('.79788457' if up else '.79788455')
    else: c=s1 if up else s0
    c/=prod(range(k-2,0,-2))
    den,coeffs=poly(k,degree,cdf)
    x=-y*y/2
    u,v=x.as_integer_ratio()
    a=coeffs[-1]
    b=1
    for h in reversed(coeffs[:-1]):
        b*=v
        a=a*u+b*h
    return c*y**(k-1+int(cdf))*F(a,den*b)

def density(k,y,up,small=False):
    assert y*y>k-1
    return bound(k,y,up,small,cdf=False)

for mass,k,r,lo,hi in [
    (670,1,97410,49645,49649),(670,2,148906,49137,49141),(670,3,185192,49253,49257),
    (630,2,141013,52174,52177),(630,3,177303,52086,52090),(630,4,206772,52122,52126),
    (616,3,174638,52959,52962),(616,4,204108,52954,52957)]:
    y,z=F(r,100000),F(r+2,100000)
    m=F(mass,1000)
    assert bound(k,y,True,True)<m-F(2,10**6) and bound(k,z,False,True)>m+F(2,10**6)
    assert F(lo,10**5)<density(k,z,False,True)<density(k,y,True,True)<F(hi,10**5)
print("§8.4 passed all eight radius, CDF-margin and density brackets.")

def radius(k,m):
    base=10**19
    lo,hi=0,8*base
    while hi-lo>3:
        mid=(hi+lo)//2
        if bound(k,F(mid,base),True)<m: lo=mid
        else:hi=mid
    a,b=F(lo,base),F(hi,base)
    assert bound(k,a,True)<m<bound(k,b,False)
    return a,b

def pressure(k,x):return x-F(k-1)/x
excluded=0
for k,m,b,cap in [(8,'.56917072221853',None,None),(9,'.56496671390892','.33492',34),
 (10,'.56143866931231','.31766',38),(11,'.55842432667586','.30281',42),
 (12,'.55581085924976','.28985',46),(17,'.54653530390456',None,None)]:
    for sg in (-1,1):
        mass=F(m)+sg*F(2,10**14)
        l,h=radius(k,mass)
        ll,hh=radius(k+1,mass)
        if sg<0:
            assert density(k,h,False)>density(k+1,ll,True)
            if b:
                assert pressure(k+1,ll)>F(b) and (4/F(b)**2-1)//1==cap
                excluded+=48-cap
        else:
            assert density(k,l,True)<density(k+1,hh,False)
            if k==8: assert density(k,h,False)>F('.55') and pressure(k,h)<F('.37')
            if k==17:assert pressure(k,h)<F('.246')
    print('C.1 verified crossing bracket and bounds, k =',k)
total=sum(48-k for k in range(9,17))
assert(total,excluded)==(284,32)
print('C.1 contact counts conditional on reduction and rank bound:',total,'total,',excluded,'excluded here,',total-excluded,'outside this check.')

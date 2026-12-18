"""Exact rational starting aperture for conditional rank-seven contacts."""
from fractions import Fraction as Q
from math import factorial,isqrt,prod
from functools import lru_cache

DEC=10**22
N=178
FAC=[factorial(j) for j in range(N+2)]
z=Q('0.797884560802865355879892119868763736951717262')
zlo,zhi=z-Q(1,10**44),z+Q(1,10**44)

def series(x,k):
    value=Q(0)
    for j in range(N,-1,-1):
        value=Q(1,FAC[j]*(k+2*j if k else 1))-x*value
    return value-x**(N+1)/(FAC[N+1]*(k+2*N+2 if k else 1)),value

@lru_cache(None)
def stats(k,r):
    assert r<=7
    x=r*r/2
    A=Q(1,prod(range(k-2,0,-2)))
    lo,hi= (A*zlo,A*zhi) if k%2 else (A,A)
    u,v=series(x,k)
    e,f=series(x,0)
    return ((lo*u*r**k,hi*v*r**k),(lo*e*r**(k-1),hi*f*r**(k-1)))

def inv(k,target,lo,hi,count=60):
    assert stats(k,lo)[0][1]<target[0]<=target[1]<stats(k,hi)[0][0]
    for _ in range(count):
        c=(lo+hi)/2
        a,b=stats(k,c)[0]
        if b<target[0]:lo=c
        elif a>target[1]:hi=c
        else:raise ValueError("overlap")
    return lo,hi

def sqrtbr(t):
    a=isqrt((t*DEC**2).numerator//(t*DEC**2).denominator)
    return Q(a,DEC),Q(a+1,DEC)

def hazard(k,r):
    (m0,m1),(p0,p1)=stats(k,r)
    return p0/(1-m0),p1/(1-m1)
def radius_at_pressure(k,b):
    r0,r1=sqrtbr(b*b+4*(k-1))
    return (b+r0)/2,(b+r1)/2

r0,r1=Q('2.65151787898'),Q('2.65151787901')
for R,sign in [(r0,1),(r1,-1)]:
    target,(p0,p1)=stats(7,R)
    a,b=inv(8,target,Q('2.84'),Q('2.85'))
    d_low=p0-stats(8,a)[1][1]
    d_high=p1-stats(8,b)[1][0]
    assert d_low>0 if sign==1 else d_high<0
    print('7/8 sign',str(R),float(d_low),float(d_high))
m0=stats(7,r0)[0][0];m1=stats(7,r1)[0][1]
assert Q('.57429373')<m0<m1<Q('.57429375')
H=Q('1.29134482');assert hazard(7,r0)[0]>H
floors='0.37990 0.37266 0.36653 0.36127 0.35667 0.35261 0.34900 0.34574 0.34279 0.34011 0.33764 0.33537 0.33327 0.33132 0.32951 0.32781 0.32621 0.32471 0.32330 0.32196 0.32070 0.31950 0.31836 0.31727 0.31623 0.31524 0.31430 0.31339 0.31252 0.31169 0.31089 0.31012 0.30937'.split()
margin=Q(1)
for k,h in enumerate(floors,8):
    r=radius_at_pressure(k,Q(h))[1]
    gap=H-hazard(k,r)[1]
    assert gap>0,(k,h,float(gap))
    margin=min(margin,gap)
assert len(floors)==33
print('33 floor margins >',float(margin))
c41=hazard(41,sqrtbr(Q(42))[1])[1]
assert c41<Q('1.29130602')<H
print('rank 41 max hazard < 1.29130602; monotone for higher effective ranks')
thresh='.58040 .57928 .57821 .57717 .57618 .57522'.split()
margin=Q(1)
for k,m in enumerate(thresh,35):
    c=hazard(k,sqrtbr(Q(k+1))[1])[1]
    R=inv(7,(Q(m),Q(m)),Q('2.65'),Q('2.67'),52)[0]
    gap=hazard(7,R)[0]-c
    assert gap>0
    margin=min(margin,gap)
print('ranks 35–40 above listed mass cutoffs excluded; min gap',float(margin))

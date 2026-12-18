"""Exact rational starting aperture for conditional rank-six contacts."""
from fractions import Fraction as Q
from math import factorial,isqrt,prod
from functools import lru_cache

DEC=10**22
N=166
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

r0,r1=Q('2.45662286658'),Q('2.45662286661')
for R,sign in [(r0,1),(r1,-1)]:
    target,(p0,p1)=stats(6,R)
    a,b=inv(7,target,Q('2.66'),Q('2.67'))
    d_low= p0-stats(7,a)[1][1]
    d_high=p1-stats(7,b)[1][0]
    assert d_low>0 if sign==1 else d_high<0
    print('6/7 sign',str(R),float(d_low),float(d_high))
m0=stats(6,r0)[0][0]; m1=stats(6,r1)[0][1]
assert Q('.58071873')<m0<m1<Q('.58071875')
H=Q('1.30501136');assert hazard(6,r0)[0]>H
floors='.41032 .40151 .39422 .38805 .38274 .37811 .37402 .37037 .36709 .36411 .36140 .35891 .35662 .35450 .35254 .35070 .34898 .34737 .34586 .34443 .34308 .34180 .34059 .33944 .33834 .33729 .33630 .33534'.split()
margin=Q(1)
for k,h in enumerate(floors,7):
    r=radius_at_pressure(k,Q(h))[1]
    gap = H-hazard(k,r)[1]
    assert gap>0,(k,h,float(gap))
    margin=min(margin,gap)
print('28 floor margins >',float(margin))
assert len(floors)==28
c35=hazard(35,sqrtbr(Q(36))[1])[1]
assert c35<Q('1.30429819')<H
print('rank 35 max hazard < 1.30429819; monotone for higher effective ranks')
thresh='.58829 .58682 .58542 .58408 .58280 .58157'.split()
margin=Q(1)
for k,m in enumerate(thresh,29):
    c=hazard(k,sqrtbr(Q(k+1))[1])[1]
    R=inv(6,(Q(m),Q(m)),Q('2.45'),Q('2.472'),52)[0]
    gap=hazard(6,R)[0]-c
    assert gap>0
    margin=min(margin,gap)
print('ranks 29–34 above listed mass cutoffs excluded; min gap',float(margin))

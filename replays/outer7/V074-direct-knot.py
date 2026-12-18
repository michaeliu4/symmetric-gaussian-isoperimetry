"""Exact directed checks on the reference radius of the chi-7/8 knot.
Outer7 variant: verify the four explicit quantile brackets in V074 section 3 instead of 376 bisections; all signed bounds remain rational."""
from fractions import Fraction as F
from math import isqrt,factorial
N=120
fc=[factorial(i) for i in range(N+2)]
def atan_bounds(q):
    y=F(1,q)
    u=sum(((-1)**i*y**(2*i+1)/F(2*i+1) for i in range(110)),F(0))
    return u,u+y**221/F(221)
a,b=atan_bounds(5);c,d=atan_bounds(239)
p0,p1=16*a-4*d,16*b-4*c
Z=10**116
G0=F(isqrt((2*Z**2*p1.denominator)//p1.numerator),Z)
G1=F(isqrt((2*Z**2*p0.denominator)//p0.numerator)+1,Z)
assert G0*G0*p1<=2<=G1*G1*p0
def S(x,k):
    a=F(0)
    for j in range(N,-1,-1):
        a=F(1,fc[j]*(k+2*j if k else 1))-x*a
    return a-x**(N+1)/F(fc[N+1]*(k+2*N+2 if k else 1)),a
def chi7(r):
    e,f=S(r*r/2,0);g,h=S(r*r/2,7)
    return (G0*r**7*g/15,G1*r**7*h/15),(G0*r**6*e/15,G1*r**6*f/15)
def chi8(r):
    x=r*r/2
    e,f=S(x,0)
    return (1-(1+x+x*x/2+x*x*x/6)*f,1-(1+x+x*x/2+x*x*x/6)*e),(r**7*e/48,r**7*f/48)
def at_radius(r):
    m,p=chi8(r)
    c=F('2.651517878994099645788268303997248678910451908815134998035564')+(r-F('2.8425131942320701928118988761091603157514654763730377'))
    lo,hi=c-F(1,10**58),c+F(1,10**58)
    assert chi7(lo)[0][1]<m[0]<=m[1]<chi7(hi)[0][0]
    g,h=chi7(hi)[1][0],chi7(lo)[1][1]
    return m,p,(lo,hi),(g-p[1],h-p[0])

R=F('2.8425131942320701928118988761091603157514654763730377')
eps=F(1,10**52)
a,b=at_radius(R),at_radius(R+eps)
for i,o in enumerate((a,b)):
    print(i,[float(v) for v in o[-1]])
assert a[-1][0]>0>b[-1][1]
print('directed bracket: reference < true R8 < reference+10^(-52)')
print('mass',float(a[0][0]),float(b[0][1]))
print('perimeter',float(b[1][0]),float(a[1][1]))
print('rank 7 pressure',float(a[2][0]-6/a[2][0]),float(b[2][1]-6/b[2][1]))
print('rank 8 pressure',float(R-7/R),float(R+eps-7/(R+eps)))

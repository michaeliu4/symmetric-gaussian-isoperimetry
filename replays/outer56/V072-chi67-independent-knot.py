"""Exact directed checks on the reference radius of the chi-6/7 knot."""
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
def chi6(r):
    x=r*r/2
    e,f=S(x,0)
    return (1-(1+x+x*x/2)*f,1-(1+x+x*x/2)*e),(r**5*e/8,r**5*f/8)
def approx7(r):
    m,p=chi7(r)
    lo,hi=F('2.4566'),F('2.4567')
    assert chi6(lo)[0][1]<m[0]<=m[1]<chi6(hi)[0][0]
    for _ in range(185):
        x=(lo+hi)/2;a,b=chi6(x)[0]
        if b<m[0]:lo=x
        elif a>m[1]:hi=x
        else:raise ValueError("indeterminate split")
    g,h=chi6(hi)[1][0],chi6(lo)[1][1]
    return m,p,(lo,hi),(g-p[1],h-p[0])
R=F('2.6632324746840749427116409423039301655560370342176264')
eps=F(1,10**52)
items=[]
for i in [-1,0,1]:
    values=approx7(R+i*eps); items.append(values)
    print(i,[float(v) for v in values[-1]])
assert items[0][-1][0]>0 and items[-1][-1][1]<0
if items[1][-1][0]>0:
    a,b=items[1],items[2]
    R0,R1=R,R+eps
    print("directed bracket: reference < true R7 < reference+10^(-52)")
elif items[1][-1][1]<0:
    a,b=items[0],items[1]
    R0,R1=R-eps,R
    print("directed bracket: reference-10^(-52) < true R7 < reference")
else: raise ValueError('center check uncertain')
print('mass',float(a[0][0]),float(b[0][1]))
print('perimeter',float(b[1][0]),float(a[1][1]))
print('rank 6 pressure',float(a[2][0]-5/a[2][0]),float(b[2][1]-5/b[2][1]))
print('rank 7 pressure',float(R0-6/R0),float(R1-6/R1))

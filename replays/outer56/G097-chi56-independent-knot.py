"""Exact brackets for the rank-5/6 larger-mass crossing; no external libraries."""
from fractions import Fraction as F
from math import isqrt,factorial

N=112
rt=F('2.47197185377463640493643421284834430838698477372')

def atan_bounds(q):
    y=F(1,q)
    u=sum(((-1)**i*y**(2*i+1)/F(2*i+1) for i in range(110)),F(0))
    return u,u+y**221/F(221)
L5,H5=atan_bounds(5); L239,H239=atan_bounds(239)
pi_lo,pi_hi=16*L5-4*H239,16*H5-4*L239
den=10**114
zlo=F(isqrt((2*den**2*pi_hi.denominator)//pi_hi.numerator),den)
zhi=F(isqrt((2*den**2*pi_lo.denominator)//pi_lo.numerator)+1,den)
assert zlo*zlo*pi_hi<=2<=zhi*zhi*pi_lo
def series(x,j0):
    # Horner with common denominators built into each coefficient.
    s=F(0)
    for j in range(N,-1,-1):
        s=F(1,factorial(j)*(1 if j0==0 else j0+2*j))-x*s
    err=x**(N+1)/F(factorial(N+1)*(1 if j0==0 else j0+2*(N+1)))
    return s-err,s

def eval6(r):
    x=r*r/2
    l,h=series(x,0)
    return (1-(1+x+x*x/2)*h,1-(1+x+x*x/2)*l), (l*r**5/8,h*r**5/8)

def mass5(r):
    l,h=series(r*r/2,5)
    return zlo*l*r**5/3,zhi*h*r**5/3

def density5(r):
    l,h=series(r*r/2,0)
    return zlo*l*r**4/3,zhi*h*r**4/3

def inv5(I):
    a,b=F('2.24'),F('2.25')
    assert mass5(a)[1]<I[0] and mass5(b)[0]>I[1]
    for _ in range(190):
        c=(a+b)/2
        cl,ch=mass5(c)
        if ch<I[0]:a=c
        elif cl>I[1]:b=c
        else:raise ArithmeticError('overlapping intervals')
    return a,b
def fmt(I,d=54):
    D=10**d
    a=I[0]*D; b=I[1]*D
    l=a.numerator//a.denominator
    u=-((-b.numerator)//b.denominator)
    def fmt1(j):
        sign='-' if j<0 else ''
        s=str(abs(j)).zfill(d+1)
        return sign+s[:-d]+'.'+s[-d:]
    return "["+fmt1(l)+", "+fmt1(u)+"]"
tests=[]
eps=F(1,10**47)
for r in [rt-eps,rt+eps]:
    M,Ps=eval6(r)
    a,b=inv5(M)
    d=(density5(b)[0]-Ps[1],density5(a)[1]-Ps[0])
    tests.append((r,M,Ps,a,b,d))
    print('R6 trial',fmt((r,r),48))
    print('j5-j6',fmt(d,55))
assert tests[0][-1][0]>0 and tests[1][-1][1]<0
_,m0,p0,a0,b0,_=tests[0]
_,m1,p1,a1,b1,_=tests[1]
print('mass',fmt((m0[0],m1[1]),49))
print('R5',fmt((a0,b1),48))
print('pressure5',fmt((a0-4/a0,b1-4/b1),48))
print('pressure6',fmt((rt-eps-5/(rt-eps),rt+eps-5/(rt+eps)),48))
print('common perimeter',fmt((p1[0],p0[1]),48))

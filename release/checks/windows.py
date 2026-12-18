"""Independent rational checks of the pressure windows at all eight finite crossings.
Floating-point bisection and Newton steps propose radii only. Every accepted
bracket is certified using rational arithmetic and the positive chi series.
"""
from fractions import Fraction as Q
from math import factorial,isqrt,gamma,exp
if not __debug__:raise RuntimeError("Run with assertions enabled")
def atan(d,m):return sum(Q((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(m))
p=16*atan(5,34)-4*atan(239,35)
P=16*atan(5,35)-4*atan(239,34)
s=10**27
c=Q(isqrt((2*s*s/P).__floor__()),s)
C=c+Q(1,s)
assert c*c*P<2<C*C*p
def bounds(n,r):
    def series(j):
        a=t=Q(1)
        for h in range(1,74):
            a*=r*r/(j+2*h)
            t+=a
        b=r*r/(j+148)
        assert b<1
        return t,t+a*b/(1-b)
    if n%2:
        d=1
        for j in range(1,n,2):d*=j
        l,u=c/d,C/d
    else:l=u=Q(1,2**(n//2-1)*factorial(n//2-1))
    e,E=series(0)
    f,F=series(n)
    lo,hi=l*r**(n-1)/E,u*r**(n-1)/e
    return lo,hi,lo*r*f/n,hi*r*F/n
def estimate(n,m):
    r=n**.5
    for _ in range(6):
        rho=r**(n-1)*exp(-r*r/2)/(2**(n/2-1)*gamma(n/2))
        a=t=1.
        for i in range(1,65):
            a*=r*r/(n+2*i)
            t+=a
        r+=(m-rho*t*r/n)/rho
    return r,rho
def cut(n):
    l,h=.5,.6
    for _ in range(42):
        m=(l+h)/2
        if estimate(n,m)[1]>estimate(n+1,m)[1]:l=m
        else:h=m
    return round(m*10**11)
def bracket(n,m):
    x=round(estimate(n,float(m))[0]*10**13)
    a,b=Q(x-2,10**13),Q(x+2,10**13)
    assert a*a>n-1
    l,u=bounds(n,a),bounds(n,b)
    assert l[3]<m<u[2]
    return u[0],l[1],a-(n-1)/a,b-(n-1)/b
for k,w in enumerate([".3349259 .3409762",".31766 .325",".30281 .31",".28985 .296",".27842 .28195",".26824 .27140",".25910 .26195",".25083684 .25341739"],9):
    bmin,bmax=map(Q,w.split())
    m=cut(k)
    t,u=Q(m-5,10**11),Q(m+5,10**11)
    lo,hi=bracket(k,t),bracket(k+1,t)
    L,H=bracket(k,u),bracket(k+1,u)
    assert lo[0]>hi[1] and L[1]<H[0]
    assert bmin<hi[2]<L[3]<bmax
    print('PASS rank',k,'mass',t,u,'pressure bounds',bmin,bmax,flush=True)

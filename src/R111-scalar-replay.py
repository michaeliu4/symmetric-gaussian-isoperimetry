#!/usr/bin/env python3
"""Independent rational replay for the finite scalar inequalities of R111.
No perimeter search, differential-equation numerics, sampling, or floating
arithmetic enter the assertions. Endpoints are rationals; interval endpoints
are rounded outwards with integer floor/ceiling on a fixed 10^-32 grid.
"""
if not __debug__:
    raise RuntimeError("Run without -O; the certificate uses assertions.")
from fractions import Fraction as F
from math import factorial, isqrt

S=10**32
def down(x): return F(x.numerator*S//x.denominator,S)
def up(x): return -down(-x)
class I:
    def __init__(self,a,b=None):
        if isinstance(a,I):
            self.l,self.h=a.l,a.h
        else:
            self.l,self.h=down(F(a)),up(F(a if b is None else b))
    def __mul__(self,other):
        o=I(other); c=[x*y for x in (self.l,self.h) for y in (o.l,o.h)]
        return I(min(c),max(c))
    __rmul__=__mul__
    def __add__(self,other):
        o=I(other);return I(self.l+o.l,self.h+o.h)
    __radd__=__add__
    def __neg__(self): return I(-self.h,-self.l)
    def __sub__(self,other):return self+-I(other)
    def __rsub__(self,other):return I(other)+-self
    def __truediv__(self,other):
        o=I(other);assert not o.l<=0<=o.h
        return self*I(1/o.h,1/o.l)
    def __rtruediv__(self,other): return I(other)/self
    def __pow__(self,k):
        assert isinstance(k,int) and k>=0
        return I(1) if k==0 else self*(self**(k-1))

def f(s): return F(s)
def atan(q,n=27):
    v=sum(((-1)**i*q**(2*i+1)/F(2*i+1) for i in range(n)),F(0))
    a=v+(-1)**n*q**(2*n+1)/F(2*n+1)
    return I(min(v,a),max(v,a))
PI=16*atan(F(1,5))-4*atan(F(1,239))
def sqrt(a):
    a=I(a);assert a.l>=0
    root=lambda t: isqrt((t.numerator*S*S)//t.denominator)
    return I(F(root(a.l),S),F(root(a.h)+1,S))
SQ=sqrt(2/PI)
def exp_neg(q):
    assert q>=0
    lo=sum(((-q)**i/F(factorial(i)) for i in range(46)),F(0))
    hi=lo+q**46/F(factorial(46))
    return I(lo,hi)
def exp_1(q):
    if q<=0: return exp_neg(-q)
    return 1/exp_neg(q)
def ex(a):
    a=I(a)
    return I(exp_1(a.l).l,exp_1(a.h).h)
def gauss0(q):  # integral of exp(-s^2/2) from zero to positive q
    assert q>=0
    lo=sum(((-1)**i*q**(2*i+1)/F(2**i*(2*i+1)*factorial(i)) for i in range(46)),F(0))
    hi=lo+q**93/F(2**46*93*factorial(46))
    return I(lo,hi)
def alpha(a):
    a=I(a);return SQ*I(gauss0(a.l).l,gauss0(a.h).h)
def minuslog(q):
    assert 0<q<=1
    t=(1-q)/(1+q);n=36
    lo=2*sum((t**(2*i+1)/F(2*i+1) for i in range(n)),F(0))
    return I(lo,lo+2*t**(2*n+1)/(F(2*n+1)*(1-t*t)))
def gt(a,b): assert I(a).l>F(b),(float(I(a).l),str(b))
def lt(a,b): assert I(a).h<F(b),(float(I(a).h),str(b))
def show(n,a):print(n, f"[{float(I(a).l):.12f}, {float(I(a).h):.12f}]")

# R111 §2: disk-versus-strip loss.
def G(r):return 1-alpha(r-1/r)-ex(-r*r/2)
def D_hi(r,y):return r*ex(-r*r/2)-SQ*ex(-y*y/2)
r0=f('1.5'); v0=1-ex(-r0*r0/2)
gt(v0,'.67')
# If alpha(y)>v0, the strip radius is below y.
y=f('.985')
assert alpha(y).l>v0.h
lt(D_hi(r0,y),'-.004')
r1,r2=f('1.96'),f('1.98')
v1,v2=[1-ex(-r*r/2) for r in (r1,r2)]
gt(G(r1),'.0006');lt(G(r2),'-.0005')
assert alpha(f('1.452')).h<v1.l and alpha(f('1.4521')).l>v1.h
assert alpha(f('1.473')).l>v2.h
lt(v2-v1,'.006')
assert r2-1/r2-f('1.452')<f('.024')
assert f('1.473')-(r1-1/r1)<f('.024')
lt(D_hi(r1,f('1.4521')),'.0092')
assert f('.0092')+f('.024')*f('.006')<f('.0095')
show('R18 G(1.96)',G(r1));show('R18 G(1.98)',G(r2));show('R18 D upper at 1.96',D_hi(r1,f('1.4521')))

# Half-mass coordinate rays.
gt(sqrt(2*minuslog(f('.5')))/2,'.588')
assert alpha(f('.675')).l>f('.5')
gt(SQ*ex(-f('.675')**2/2),'.63')

# R111 small waist: whole inward normal and four Gaussian bins.
u=f('.55')
M=ex(u*u/2)*(sqrt(PI/2)-gauss0(u))
lt(M,'.85')
assert f('.586')*f('.85')<f('.5')
cuts=[f('0'),f('.3'),f('.7'),f('1.3')]
cdfs=[alpha(r) for r in cuts]+[I(1)]
mom=[SQ*ex(-r*r/2) for r in cuts]+[I(0)]
lm=list(map(f,['.2358','.2802','.2903','.1935']))
lf=list(map(f,['.0351','.1382','.2817','.3427']))
N=I(0)
for j in range(4):
    gt(cdfs[j+1]-cdfs[j],lm[j]);gt(mom[j]-mom[j+1],lf[j])
    N+=sqrt(lf[j]**2+lm[j]**2/6)
gt(N,'.939166');gt(N*N,F(7,11)+f('1.46')/6)
c=f('1.475')/16;t=f('.25')
B=ex(-t)-f('.5')+c*ex(t)
gt(B,'.39717');assert f('.25')*f('.25')<f('.39717')/6
# Derivative bound on [0,1/4] for (7/11)B0 + 1.46x/4.
lt(F(7,11)*(-ex(-t)+c*ex(t))+f('1.46')/4,0)
gt(F(7,11)*B+f('1.46')/16,f('.586')**2)
show('R20 M(.55)',M);show('R20 four-bin sum',N);show('R20 minimum P^2 lower bound',F(7,11)*B+f('1.46')/16)

# R111 large waist: six endpoint pairs, no interior sampling.
for l,h,neg,pos in [
    ('.5','.55','.328','.319'),('.55','.62','.292','.250'),('.62','.7','.246','.171'),
    ('.7','.8','.122','.102'),('.8','.9','.071','.044'),('.9','1','.025','.011')
]:
    l,h=f(l),f(h);K=1/(4*ex(-h*h)-1);A=1+K
    if h<=f('.7'):
        lower=ex(-K*(1-l*l)/2)*(2*(A+1)/(A*A*(A+3))-A*ex(-1-(1-h*h)/2)*2/((A+1)*(A+2)))
    else:
        lower=ex(-A/2-K*(1-l*l)/2-A*ex(-1-(2-h*h)/2))*(A+1)/(sqrt(2)*A*A)
    upper=minuslog(l)-(1-l*l)/2
    gt(lower,neg);lt(upper,pos);assert f(neg)>f(pos)
    show(f'R21 [{float(l):.2f},{float(h):.2f}] lower',lower)
    show('  positive part upper',upper)
rlo,rhi=f('1.53817'),f('1.53818')
F3=lambda r:alpha(r)-SQ*r*ex(-r*r/2)
lt(F3(rlo),'.5');gt(F3(rhi),'.5')
per=SQ*rlo*rlo*ex(-rlo*rlo/2)
lt(per,'.57835');assert f('.57835')<f('.586')-f('.007125')
show('ball half perimeter upper',per)
print('All finite scalar inequalities passed with exact rational outward intervals.')

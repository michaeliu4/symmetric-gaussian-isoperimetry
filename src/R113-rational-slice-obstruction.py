#!/usr/bin/env python3
"""Exact scalar replay for the S^3 angular-profile relaxation obstruction."""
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


def sin(x):
    v=sum(((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(16)),F(0))
    return I(v,v+x**33/factorial(33))
def cos(x):
    v=sum(((-1)**j*x**(2*j)/factorial(2*j) for j in range(16)),F(0))
    return I(v,v+x**32/factorial(32))
for th,w,cap,alo in [('.814','.2','.6731','.0465'),('1.067','.41','.977','0')]:
    th,w=f(th),f(w)
    gt(2/PI*(th-sin(th)*cos(th)),w)
    lt(4/PI*sin(th)**2,cap)
    assert w*(1-w)-f(cap)**2/4>f(alo)
L=minuslog(F(1,2));gt(L,'.69314718');lt(L,'.69314719')
def g(s,t):return (ex(-s)-ex(-t))/(t-s)
a=f('.0465')
s1=a/f('.4')*g(L/f('.41'),L/f('.2'));s2=a/f('1.6')*(g(L,L/f('.8'))-g(L/f('.8'),L/f('.59')))
gt(s1,'.01002');gt(s2,'.00282');lt(sqrt(2*L), '1.17742')
rp=sqrt(2*L)*(f('.5')-s1-s2);lt(rp,'.5736')
l,h=f('1.6783'),f('1.6784')
gt((1+l)*ex(-l),'.5');lt((1+h)*ex(-h),'.5')
# x sqrt(2x)e^(-x) is decreasing at x>3/2.
gt(h*sqrt(2*h)*ex(-h),'.5740')
show('High-radius angular saving',s1);show('Low-radius angular saving',s2);show('Scalar relaxation upper bound',rp);show('Four-ball lower bound',h*sqrt(2*h)*ex(-h))
print('All exact scalar inequalities passed.')

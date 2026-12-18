"""Small exact rational interval arithmetic for positive root substitutions."""
from fractions import Fraction as F
from sympy import integer_nthroot
class Config: dps=70
mp=Config()
class mpf:
    def __init__(self,v=0,hi=None):
        if isinstance(v,mpf): self.lo,self.hi=v.lo,v.hi
        else: self.lo,self.hi=F(v),F(v if hi is None else hi)
    def __add__(a,b):
        b=mpf(b); return mpf(a.lo+b.lo,a.hi+b.hi)
    __radd__=__add__
    def __neg__(a): return mpf(-a.hi,-a.lo)
    def __sub__(a,b): return a+-mpf(b)
    def __rsub__(a,b): return mpf(b)+-a
    def __mul__(a,b):
        b=mpf(b); vals=[a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi]
        return mpf(min(vals),max(vals))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=mpf(b); assert b.lo*b.hi>0
        return a*mpf(1/b.hi,1/b.lo)
    def __rtruediv__(a,b): return mpf(b)/a
    def __pow__(a,b):
        b=mpf(b); assert b.lo==b.hi
        power=b.lo
        if power.denominator!=1:
            assert power.numerator==1
            return root(a,power.denominator)
        n=power.numerator
        if n<0: return 1/(a**(-n))
        if n==0: return mpf(1)
        if a.lo<0<a.hi and n%2==0:
            return mpf(0,max(a.lo**n,a.hi**n))
        vals=[a.lo**n,a.hi**n]; return mpf(min(vals),max(vals))
    def __lt__(a,b):
        b=mpf(b)
        if a.hi<b.lo: return True
        if a.lo>=b.hi: return False
        raise ArithmeticError('overlapping strict comparison')
    def __le__(a,b):
        b=mpf(b)
        if a.hi<=b.lo: return True
        if a.lo>b.hi: return False
        raise ArithmeticError('overlapping comparison')
    def __gt__(a,b): return mpf(b)<a
    def __ge__(a,b): return mpf(b)<=a
    def __bool__(a):
        if a.lo==a.hi==0: return False
        assert a.lo>0 or a.hi<0
        return True
    def __float__(a): return float((a.lo+a.hi)/2)
    def __repr__(a): return str((float(a.lo),float(a.hi)))
def root(a,n):
    a=mpf(a); assert a.lo>=0
    scale=10**40
    def floor_root(v):
        x=v*scale**n
        return int(integer_nthroot(x.numerator//x.denominator,n)[0])
    lo=floor_root(a.lo); hi=floor_root(a.hi)+1
    return mpf(F(lo,scale),F(hi,scale))
def sqrt(a): return root(a,2)

"""Exact rational interval operations; square roots enclosed by integer arithmetic."""
from fractions import Fraction as F
from math import isqrt, factorial
class I:
 def __init__(self,a=0,b=None):
  if isinstance(a,I):self.lo,self.hi=a.lo,a.hi;return
  self.lo=F(str(a)) if isinstance(a,float) else F(a)
  self.hi=self.lo if b is None else F(b)
  assert self.lo<=self.hi
 def __add__(self,b):
  b=I(b);return I(self.lo+b.lo,self.hi+b.hi)
 __radd__=__add__
 def __neg__(self):return I(-self.hi,-self.lo)
 def __sub__(self,b):return self+-I(b)
 def __rsub__(self,b):return I(b)+-self
 def __mul__(self,b):
  b=I(b);v=[x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)];return I(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(self,b):
  b=I(b);assert not b.lo<=0<=b.hi;return self*I(1/b.hi,1/b.lo)
 def __rtruediv__(self,b):return I(b)/self
 def __pow__(self,p):
  p=I(p);assert p.lo==p.hi;p=p.lo
  if p.denominator==2:return self.sqrt()**p.numerator
  assert p.denominator==1;n=int(p)
  if n<0:return 1/(self**(-n))
  if n==0:return I(1)
  if n%2==0 and self.lo<0<self.hi:return I(0,max(abs(self.lo),abs(self.hi))**n)
  v=[self.lo**n,self.hi**n];return I(min(v),max(v))
 def sqrt(self):
  assert self.lo>=0;N=10**60
  lo=F(isqrt((self.lo.numerator*N*N)//self.lo.denominator),N)
  hi=F(isqrt((self.hi.numerator*N*N)//self.hi.denominator)+1,N)
  return I(lo,hi)
 def __lt__(self,b):
  b=I(b)
  if self.hi<b.lo:return True
  if self.lo>=b.hi:return False
  raise ArithmeticError("Undecided interval branch")
 def __le__(self,b):return self.hi<=I(b).lo
 def __gt__(self,b):return self.lo>I(b).hi
 def __ge__(self,b):
  b=I(b)
  if self.lo>=b.hi:return True
  if self.hi<b.lo:return False
  raise ArithmeticError("Undecided interval branch")
 def __repr__(self):return '[%.14g, %.14g]'%(float(self.lo),float(self.hi))
 def exp(self):
  def ex(x):
   if x<0:
    z=ex(-x);return I(1/z.hi,1/z.lo)
   assert x<10
   n=50;t=sum(x**j/F(factorial(j)) for j in range(n+1))
   return I(t,t+x**(n+1)/factorial(n+1)/(1-x/F(n+2)))
  return I(ex(self.lo).lo,ex(self.hi).hi)
class IMath:
 mpf=I
 @staticmethod
 def sqrt(x):return I(x).sqrt()
 @staticmethod
 def nstr(x,n=14):return repr(I(x))
def atan_bounds(d,n=110):
 a=sum(F((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(n));b=a+F((-1)**n,(2*n+1)*d**(2*n+1));return I(min(a,b),max(a,b))
PI=16*atan_bounds(5)-4*atan_bounds(239);SQRTPI=PI.sqrt()
def gammahalf(n):
 if n%2==0:return I(factorial(n//2-1))
 k=(n-1)//2;return SQRTPI*F(factorial(2*k),4**k*factorial(k))
def moment(k,j,rho):return (I(2)/rho)**F(j,2)*gammahalf(k+j+1)/gammahalf(k+1)

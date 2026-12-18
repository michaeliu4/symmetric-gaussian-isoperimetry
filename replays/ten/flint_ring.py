"""Exact univariate replacement for the small SymPy ring API used in V059--66.
No Bernstein transform or sign test is changed. fmpq_poly stores rationals exactly.
"""
import sys
from pathlib import Path
from fractions import Fraction
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'outer56/vendor'))
from flint import fmpq,fmpq_poly
class RationalDomain:
 zero=fmpq(0)
 one=fmpq(1)
 def __call__(self,a,b=1):
  aa=Fraction(str(a));bb=Fraction(str(b));z=aa/bb
  return fmpq(z.numerator,z.denominator)
QQ=RationalDomain()
class IntegerCoefficients:
 def __init__(self,p):self.p=p
 def get(self,key,default=0):
  assert isinstance(key,tuple) and len(key)==1 and key[0]>=0
  return int(self.p[key[0]]) if key[0]<len(self.p) else default
class Polynomial:
 __slots__=('z',)
 def __init__(self,z):
  if isinstance(z,Polynomial):self.z=z.z
  elif isinstance(z,fmpq_poly):self.z=z
  elif isinstance(z,(list,tuple)):self.z=fmpq_poly([QQ(v) for v in z])
  else:self.z=fmpq_poly([QQ(z)])
 def __add__(self,o):return Polynomial(self.z+Polynomial(o).z)
 __radd__=__add__
 def __neg__(self):return Polynomial(-self.z)
 def __sub__(self,o):return self+-Polynomial(o)
 def __rsub__(self,o):return Polynomial(o)+-self
 def __mul__(self,o):return Polynomial(self.z*Polynomial(o).z)
 __rmul__=__mul__
 def __truediv__(self,o):
  assert not isinstance(o,Polynomial)
  return Polynomial(self.z/QQ(o))
 def __pow__(self,n):
  assert isinstance(n,int) and n>=0
  return Polynomial(self.z**n)
 def diff(self,var):
  assert isinstance(var,Polynomial) and var.z==fmpq_poly([0,1])
  return Polynomial(self.z.derivative())
 def degree(self):return self.z.degree()
 def clear_denoms(self):return int(self.z.denom()),IntegerCoefficients(self.z.numer())
class Ring:
 zero=Polynomial(0)
def ring(names,domain):
 assert names=='x' and domain is QQ
 return Ring(),Polynomial([0,1])

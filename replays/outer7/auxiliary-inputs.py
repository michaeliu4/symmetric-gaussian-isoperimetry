"""Independent rational endpoint/constant checks, no witness optimization."""
from fractions import Fraction as F
from math import factorial, prod
import ast
from pathlib import Path

def Q(x):return F(str(x))
class I:
 def __init__(self,a,b=None):self.a=Q(a);self.b=Q(a if b is None else b)
 def __add__(self,o):
  if not isinstance(o,I):o=I(o)
  return I(self.a+o.a,self.b+o.b)
 __radd__=__add__
 def __neg__(self):return I(-self.b,-self.a)
 def __sub__(self,o):return self+-o if isinstance(o,I) else self+-I(o)
 def __rsub__(self,o):return I(o)+-self
 def __mul__(self,o):
  if not isinstance(o,I):o=I(o)
  v=[self.a*o.a,self.a*o.b,self.b*o.a,self.b*o.b]
  return I(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(self,o):
  if not isinstance(o,I):o=I(o)
  assert o.a>0 or o.b<0
  return self*I(1/o.b,1/o.a)
 def __pow__(self,k):
  if k==2:
   v=[self.a**2,self.b**2];return I(0 if self.a<=0<=self.b else min(v),max(v))
  z=I(1)
  for _ in range(k):z=z*self
  return z

for n,R,ze,blo,bhi,zlo,zhi,B,limits,caps in [
 (8,I('2.8425131942320701928118988761091603157514654763730377','2.8425131942320701928118988761091603157514654763730378'),Q('.74'),Q('.3799'),Q('.411'),Q('.179'),Q('1.86'),Q('.043'),['.042748','.041879'],[('.3799','.38','2.134'),('.38','.39','2.170'),('.39','.40','2.206'),('.40','.41','2.241'),('.41','.411','2.245')]),
 (9,I('3.021'),Q('.77'),Q('.37266'),Q('.411'),Q('.177'),Q('1.88'),Q('.0394'),['.039018','.039347'],[('.37266','.38','2.150'),('.38','.39','2.186'),('.39','.40','2.221'),('.40','.41','2.256'),('.41','.411','2.259')])]:
 b=I(blo,bhi);eta=(R-ze)/(R**2-b*R+1);c=(ze+eta)/R
 assert (2*c-b*eta).a>0 and (2*eta-b*c).a>0
 hazard=Q('6.101' if n==8 else '6.15')
 assert max(Q(hi)+Q(cap)/Q(lo) for lo,hi,cap in caps)<hazard
 assert 3*zlo+1/zlo>hazard and 3*zhi+1/zhi>hazard
 for z,bnum,limit in [(zlo,bhi,Q(limits[0])),(zhi,blo,Q(limits[1]))]:
  en=(R-ze)/(R**2-bnum*R+1);cn=(ze+en)/R
  numerator=cn*z-en
  assert numerator.b<0 if z==zlo else numerator.a>0
  ratio=numerator**2/(1-bhi*z+z*z)
  assert ratio.b<limit<B
  print('price endpoint',n,z,float(ratio.b),'bound',limit)

# Constants used in the Taylor transfers: exact rational overestimates.
df37=prod(range(1,38,2))
assert F(16**8*df37,48*factorial(38)*2**38)<Q('5.11e-27')
assert Q('17.6')**10*df37/(384*factorial(38)*2**38)<Q('4.3e-25')
assert 2*Q('1e-23')*10**16<Q('1e-6')
assert 2*Q('1e-27')*10**18<Q('1e-6')
assert Q('3.56')*55/F(4**33)/(1-Q('.25'))<Q('1e-17')
assert 2*Q('1e-17')*10**10<Q('1e-6')
assert Q('2.84')**7*Q('.000266')>Q('.35')
assert Q('.29')*(Q('.39')-Q('.38867'))>Q('.00038')
assert Q('.29')*(Q('.395')-Q('.38867'))>Q('.00183')
assert Q('.29')*(Q('.40')-Q('.38867'))>Q('.00328')
print('Exact transfer factors and omega floors passed')

# Compare every source decimal as its lexeme, avoiding an implicit float
# interpretation when inspecting witness-array values.
for name in ['G103-chi7-ranks-36-40-replay.py','G104-chi7-ranks-29-35-replay.py','G105-chi7-ranks-14-16-replay.py','G106A-chi7-replay.py','G106B-chi7-replay.py','G106C-chi7-replay.py']:
 source=Path(name).read_text(); tree=ast.parse(source)
 decimals=[node for node in ast.walk(tree) if isinstance(node,ast.Constant) and isinstance(node.value,float)]
 assert all(Q(ast.get_source_segment(source,node))==Q(str(node.value)) for node in decimals)
 print('decimal lexemes preserved',name,len(decimals))

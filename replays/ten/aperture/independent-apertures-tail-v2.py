"""New rational interval audit of G074/G084 and algebraic R093/G085 gates.
All decisions exact; display conversions are not decision inputs.
"""
from fractions import Fraction as F
from math import isqrt,comb
from functools import lru_cache
S=10**110
class I:
 def __init__(self,x=0,hi=None):
  if hi is not None:self.lo,self.hi=x,hi
  elif isinstance(x,I):self.lo,self.hi=x.lo,x.hi
  else:
   x=F(str(x));self.lo=x.numerator*S//x.denominator;self.hi=-((-x.numerator*S)//x.denominator)
 def __add__(a,b):
  b=I(b);return I(a.lo+b.lo,a.hi+b.hi)
 __radd__=__add__
 def __neg__(a):return I(-a.hi,-a.lo)
 def __sub__(a,b):return a+-I(b)
 def __rsub__(a,b):return I(b)+-a
 def __mul__(a,b):
  b=I(b);v=[a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi];return I(min(v)//S,-((-max(v))//S))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=I(b);assert b.lo>0
  return a*I(S*S//b.hi,-((-S*S)//b.lo))
 def __rtruediv__(a,b):return I(b)/a
 def __pow__(a,k):
  v=I(1)
  for _ in range(k):v=v*a
  return v
 def sqrt(a):
  assert a.lo>=0;return I(isqrt(a.lo*S),isqrt(a.hi*S)+1)
 def view(a):return [float(F(a.lo,S)),float(F(a.hi,S))]
def pos(a):assert a.lo>0,a.view()
def atan(q):
 a=sum((I(F((-1)**j,(2*j+1)*q**(2*j+1))) for j in range(100)),I(0));e=I(F(1,201*q**201));return I(a.lo-e.hi,a.hi+e.hi)
PI=16*atan(5)-4*atan(239);SQ=(2/PI).sqrt()
@lru_cache(None)
def chi(n,lo,hi):
 r=I(lo,hi);z=-(r*r/2);t=I(1);e=I(1);c=I(F(1,n))
 for j in range(1,251):
  t=t*z/j;e=e+t;c=c+t/(n+2*j)
 # absolute next term followed by decreasing ratios; alternating tail also safe with symmetric bound.
 tail=max(abs(t.lo),abs(t.hi))*max(abs(z.lo),abs(z.hi))//S//251+10
 e=I(e.lo-tail,e.hi+tail);c=I(c.lo-tail,c.hi+tail)
 alpha=SQ if n%2 else I(1)
 for j in range(n-2,0,-2):alpha=alpha/j
 return alpha*r**(n-1)*e,alpha*r**n*c
def at(n,r):r=I(r);return chi(n,r.lo,r.hi)
def quant(n,m):
 m=I(m);T=10**42;lo,hi=0,6*T
 while hi-lo>1:
  mid=(lo+hi)//2;v=at(n,F(mid,T))[1]
  if v.hi<m.lo:lo=mid
  elif v.lo>m.hi:hi=mid
  else:raise AssertionError('quantile precision')
 return I(F(lo,T))+I(0, (S+T-1)//T)
def haz(n,m):
 r=quant(n,m);rho,c=at(n,r);return rho/(1-I(m))
def pressure(n,m):
 r=quant(n,m);return r-(n-1)/r
def edge(n):return ahaz(n,2/(I(n+1).sqrt()))
def ahaz(n,b):
 b=I(b);r=(b+(b*b+4*(n-1)).sqrt())/2;rho,c=at(n,r);return rho/(1-c)
def j(n,m):return at(n,quant(n,m))[0]
from math import prod,factorial
assert sum(F(3)**j/factorial(j) for j in range(31))+2*F(3)**31/factorial(31)<F('20.1')
assert F(201*prod(range(1,24,2)),500*factorial(24))*F(1,2)**24<F('1.3e-20')
assert F(201*prod(range(1,24,2)),500*factorial(24))*F(1,2)**22<F('5.1e-20')
print('Repaired V066 Taylor bounds PASS using exp(3)<20.1',flush=True)
# T093--95 spectral prices are NOT checked by their radial scripts. Check all 42 here.
import ast
from pathlib import Path
for filename,Ustars,Bs in [('T093-rational-sign-replay.py',{5:'2.15',6:'2.37',7:'2.58'},{5:'2.662',6:'2.586',7:'2.514'}),('T094-rational-sign-replay.py',{5:'2.10',6:'2.23',7:'2.38'},{5:'2.662',6:'2.586',7:'2.514'}),('T095-rational-sign-replay.py',{6:'2.24',7:'2.42'},{6:'2.637',7:'2.577'})]:
 tree=ast.parse(Path(filename).read_text());tables=[]
 for node in tree.body:
  if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id.upper()=='ROWS' for t in node.targets):tables=ast.literal_eval(node.value)
 if not tables:
  for node in ast.walk(tree):
   if isinstance(node,ast.For) and isinstance(node.iter,(ast.List,ast.Tuple)):
    try: candidate=ast.literal_eval(node.iter)
    except (ValueError,TypeError): continue
    if candidate and isinstance(candidate[0],list) and candidate[0] and isinstance(candidate[0][0],list) and len(candidate[0][0])==8:
     assert not tables,filename
     tables=candidate
 assert len(tables)=={'T093-rational-sign-replay.py':10,'T094-rational-sign-replay.py':14,'T095-rational-sign-replay.py':18}[filename],filename
 margins=[]
 for record in tables:
  row=record[0];n=int(row[0]);b0,b1,lo,P0,P1=map(I,[row[1],row[2],row[5],row[6],row[7]]);tau=I('.6');U=I(Ustars[n]);Bn=I(Bs[n])
  def fun(z):
   D=((1+b1*z)**2-4*z*z).sqrt();return ((1+b1*z-D)/2,(b1-(b1*(1+b1*z)-4*z)/D)/2)
  Fl,Fpl=fun(lo);Ft,Fpt=fun(tau);C=(Fl-Ft-Fpt*(lo-tau))/((lo-tau)**2)
  pos(C);pos(lo-b1/(4-b1*b1));pos(b0*(1+2*Fl)/lo-Bn);pos(1+2*Fl-2*lo*Fpl)
  wanted0=(1-n*Ft+n*tau*Fpt)/C-n*tau*tau+U*U/n
  wanted1=-Fpt/C+2*tau-2*U/n
  for gap in (P0-wanted0,P1-wanted1):pos(gap-I('1.9e-7'));margins.append(gap.lo)
 print('spectral prices',filename,len(tables),'PASS minimum',min(margins)/S,flush=True)

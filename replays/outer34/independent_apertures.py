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
floors3='.576 .556 .542 .530 .521 .514 .507 .502 .497 .493 .489 .486 .483'.split()
floors4='.50157 .48716 .47601 .46703 .45960 .45331 .44788 .44315 .43896 .43522 .43185 .42880 .42602 .42347 .42112 .41894 .41692 .41503'.split()
for k,floors,m0,ref in [(3,floors3,'.617634','1.382484'),(4,floors4,'.60058488','1.34690817')]:
 h=haz(k,m0); gaps=[]
 for n,b in enumerate(floors,k+1):
  a=ahaz(n,b);pos(I(ref)-a);pos(h-a);gaps.append(h.lo-a.hi)
 capn=17 if k==3 else 23;pos(h-edge(capn))
 print('lower floors',k,len(floors),'minimum gap',min(gaps)/S,'edge',capn,edge(capn).view(),flush=True)
for k,upper,ms in [(3,11,'.64171 .63604 .63094 .62634 .62215 .61831'),(4,17,'.61489 .61175 .60884 .60613 .60359 .60122')]:
 for n,m in enumerate(ms.split(),upper):pos(haz(k,m)-edge(n))
 print('cutoffs',k,6,flush=True)
for m,k,sign in [('.617634',3,1),('.617635',3,-1),('.60058488',4,1),('.60058489',4,-1)]:
 diff=j(k,m)-j(k+1,m);pos(sign*diff);print('knot',k,m,diff.view(),flush=True)
for n in range(5,17):pos(j(n,'.617634')-j(3,'.617634'))
for k,ma,mb in [(3,'.617634','.646214'),(4,'.60058488','.617635')]:
 for m in (ma,mb):
  r=quant(k,m);pos(r*r-(k-1));pos(k+1-r*r)
print('round separation and local BV radius windows passed',flush=True)
# Source-specific R093 degree-12 certificate, generated anew with fractions.
class P(tuple):
 def __new__(cls,x):return tuple.__new__(cls,x if isinstance(x,(list,tuple)) else (F(x),))
 def __add__(a,b):
  b=P(b);return P([(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))])
 __radd__=__add__
 def __neg__(a):return P([-v for v in a])
 def __sub__(a,b):return a+-P(b)
 def __rsub__(a,b):return P(b)+-a
 def __mul__(a,b):
  b=P(b);v=[F(0)]*(len(a)+len(b)-1)
  for i,x in enumerate(a):
   for j,y in enumerate(b):v[i+j]+=x*y
  return P(v)
 __rmul__=__mul__
 def __truediv__(a,b):return a*F(1,b)
 def __pow__(a,k):
  v=P(1)
  for _ in range(k):v=v*a
  return v
def bern(p,l,h,N):
 c=[sum(p[m]*comb(m,j)*l**(m-j)*(h-l)**j for m in range(j,len(p))) for j in range(len(p))]
 return [sum(c[j]*F(comb(i,j),comb(N,j)) for j in range(min(i+1,len(c)))) for i in range(N+1)]
z=P([0,1]);mins=[]
for n,(b,L) in enumerate(zip('.5015 .487 .476 .467 .4595 .4533 .4478 .4431 .4389 .4352 .4318 .4288 .426 .4234 .4211 .4189 .4169 .415'.split(),'9.3 10.5 11.5 12.5 13.4 14.3 15.1 15.9 16.7 17.5 18.2 18.9 19.6 20.2 20.9 21.5 22.1 22.7'.split()),5):
 b,L=F(b),F(L);d=n-1;y=z*z/L**2;B=3-(z-b)**2/d;II=1+2*y;p=b*b*II*(II-B*y)-y*(1-y)*B**2
 # upper sqrt rounded outwards at 10^-12.
 root=F(isqrt((n+1)*10**24)+1,10**12)
 vals=[]
 for i in range(4*int(root)+5):
  l,h=max(b,F(i,4)),min(root,F(i+1,4))
  if l<h:vals.extend(bern(p,l,h,12))
 assert min(vals)>F('.000026');mins.append(min(vals))
print('R093 eighteen exact circumradius gates min',float(min(mins)),flush=True)
# Exact V061 irrational knot and normalized Gaussian seeds, independently enclosed.
R0=F('2.044179603970080832725097017466');eps=F(1,10**36)
for idx in (0,1):
 rr=R0-F(1-idx,10**30);yy=F('1.749477376052817471390573958968938619')+F(idx,10**30)
 p4,c4=at(4,rr);pl,cl=at(3,yy-eps);ph,ch=at(3,yy+eps)
 pos(c4-cl);pos(ch-c4)
 gap=p4-at(3,I(yy-eps)+I(0,I(2*eps).hi))[0]
 pos(gap if idx else -gap)
 print('V061 true-knot endpoint',idx,gap.view(),flush=True)
for y,seed in enumerate([89755598623214853,2710384225924941,30109648983107,123051253486,185000077,102321,21],3):
 g=at(4,y)[0]/(I(y)**3/2)/(at(4,R0)[0]/(I(R0)**3/2));delta=g-I(F(seed,10**18))
 assert max(abs(delta.lo),abs(delta.hi))<I('1e-18').lo
print('V061 seven normalized Gaussian seeds passed',flush=True)
for n,seeds in [(15,[26183830846252,941165215539959,2126748965391939,671492639817457,42280517764158,641841817661]),(16,[13748346233561,741266546645093,2233384511209551,881451740169968,66600704904767,1179541777470])]:
 for y,seed in enumerate(seeds,2):
  gap=y*at(n,y)[0]-I(F(seed,10**15));assert max(abs(gap.lo),abs(gap.hi))<I('1e-13').lo
print('G076 twelve exact seed enclosures passed',flush=True)
from math import prod,factorial
assert sum(F(3**j,factorial(j)) for j in range(31))+F(2*3**31,factorial(31))<F(201,10)
assert F(9*prod(range(1,20,2)),factorial(20))*F(1,2)**18<F('1e-13')
assert F(9*prod(range(1,20,2)),factorial(20))*F(1,2)**20+F(104,10**18)<F('1e-14')
assert F(201*prod(range(1,24,2)),500*factorial(24))*F(1,2)**24<F('1.3e-20')
assert F(201*prod(range(1,24,2)),500*factorial(24))*F(1,2)**22<F('5.1e-20')
print('V061 and V066 Fourier Gaussian Taylor reserves passed',flush=True)
# T093--95 spectral prices are NOT checked by their radial scripts. Check all 42 here.
import ast
from pathlib import Path
for filename,Ustars,Bs in [('T093-rational-sign-replay.py',{5:'2.15',6:'2.37',7:'2.58'},{5:'2.662',6:'2.586',7:'2.514'}),('T094-rational-sign-replay.py',{5:'2.10',6:'2.23',7:'2.38'},{5:'2.662',6:'2.586',7:'2.514'}),('T095-rational-sign-replay.py',{6:'2.24',7:'2.42'},{6:'2.637',7:'2.577'})]:
 tree=ast.parse(Path(filename).read_text());tables=[]
 for node in tree.body:
  if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id.upper()=='ROWS' for t in node.targets):tables=ast.literal_eval(node.value)
 if not tables:
  for node in tree.body:
   if isinstance(node,ast.For) and isinstance(node.iter,(ast.List,ast.Tuple)):
    candidate=ast.literal_eval(node.iter)
    if candidate and isinstance(candidate[0],(list,tuple)) and isinstance(candidate[0][0],(list,tuple)):
     tables=candidate;break
 assert len(tables)=={'T093-rational-sign-replay.py':10,'T094-rational-sign-replay.py':14,'T095-rational-sign-replay.py':18}[filename],(filename,len(tables))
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

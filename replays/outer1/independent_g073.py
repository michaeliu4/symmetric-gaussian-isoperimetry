"""Outward integer interval reconstruction of G073, including exact-knot cancellation.
Every arithmetic operation encloses the true value on a 10^-60 grid.
R,J,tau intervals are manuscript inputs, checked separately in anchors.py.
"""
from fractions import Fraction
from math import comb
from pathlib import Path
import re
S=10**60
def ceildiv(a,b):return -((-a)//b)
class I:
 def __init__(self,a=0,b=None):
  if isinstance(a,I):self.lo,self.hi=a.lo,a.hi;return
  f=Fraction(str(a));self.lo=f.numerator*S//f.denominator
  f=Fraction(str(a if b is None else b));self.hi=ceildiv(f.numerator*S,f.denominator)
 @staticmethod
 def raw(a,b):
  o=I();o.lo=a;o.hi=b;return o
 def __add__(a,b):
  if isinstance(b,P):return b+a
  b=I(b);return I.raw(a.lo+b.lo,a.hi+b.hi)
 __radd__=__add__
 def __neg__(a):return I.raw(-a.hi,-a.lo)
 def __sub__(a,b):return -b+a if isinstance(b,P) else a+-I(b)
 def __rsub__(a,b):return I(b)+-a
 def __mul__(a,b):
  if isinstance(b,P):return b*a
  b=I(b);s=[a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi];return I.raw(min(s)//S,ceildiv(max(s),S))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=I(b);assert b.lo*b.hi>0
  inv=I.raw(S*S//b.hi,ceildiv(S*S,b.lo));return a*inv
 def __rtruediv__(a,b):return I(b)/a
 def __pow__(a,n):
  assert n>=0
  out=I(1)
  for _ in range(n):out=out*a
  return out
 def __repr__(a):return f'[{a.lo/S},{a.hi/S}]'
class P:
 def __init__(self,a=0):self.a=[I(z) for z in a] if isinstance(a,list) else [I(a)]
 def __add__(a,b):
  b=b if isinstance(b,P) else P(b)
  return P([(a.a[i] if i<len(a.a) else I())+(b.a[i] if i<len(b.a) else I()) for i in range(max(len(a.a),len(b.a)))])
 __radd__=__add__
 def __neg__(a):return P([-z for z in a.a])
 def __sub__(a,b):return a+-b if isinstance(b,P) else a+-I(b)
 def __rsub__(a,b):return -a+b
 def __mul__(a,b):
  b=b if isinstance(b,P) else P(b);out=[I() for _ in range(len(a.a)+len(b.a)-1)]
  for i,z in enumerate(a.a):
   for j,w in enumerate(b.a):out[i+j]=out[i+j]+z*w
  return P(out)
 __rmul__=__mul__
 def __truediv__(a,b):return a*(I(1)/b)
 def __pow__(a,n):
  out=P(1)
  for _ in range(n):out=out*a
  return out
 def diff(a):return P([z*j for j,z in enumerate(a.a)][1:])
 def integ(a):return P([I()]+[z/(j+1) for j,z in enumerate(a.a)])
x=P([0,1])
from functools import lru_cache
@lru_cache(None)
def transforms(m,lo,hi,N):
 l,h=I(lo),I(hi);span=h-l
 lp=[I(1)];sp=[I(1)]
 for j in range(m):lp.append(lp[-1]*l);sp.append(sp[-1]*span)
 T=[[comb(j,k)*lp[j-k]*sp[k] for j in range(k,m)] for k in range(m)]
 B=[[I(Fraction(comb(i,j),comb(N,j))) for j in range(min(i,m-1)+1)] for i in range(N+1)]
 return T,B

def bern(p,lo,hi,N=76):
 assert len(p.a)<=N+1
 T,B=transforms(len(p.a),lo,hi,N)
 aa=[sum((p.a[j]*t for j,t in enumerate(row,start=k)),I()) for k,row in enumerate(T)]
 out=[sum((aa[j]*t for j,t in enumerate(row)),I()) for row in B]
 m=min(z.lo for z in out);assert m>0,(str(lo),str(hi),m/S);return m/S
s=Path('../../src/G073-RANK-THREE-DISK-CONTACT-AND-EXACT-TIE.md').read_text()
coeffs=[]
for line in s.splitlines():
 if re.match(r'^[1-5] \d+ \|',line):
  a,c=line.split('|');idx,lam=map(int,a.split());coeffs.append((I(Fraction(lam,10**10)),[I(Fraction(int(z),10**10)) for z in c.split()]))
R=I('1.804492794994589507','1.804492794994589509');J=I('.510007742681526466','.510007742681526468');tau=I('.646213726671989377','.646213726671989379');B=R-2/R
specs=[(B,'.700','1.675',0,None),('.700','.702','1.65','.3465','-.145'),('.702','.704','1.65','.3465','-.145'),('.704','.708','1.625','.4095','-.154'),('.708','.712','1.60','.4095','-.170')]
for row,((lam,cs),(b0,b1,h,k,last)) in enumerate(zip(coeffs,specs)):
 b0,b1,h,k=map(I,(b0,b1,h,k));mins=[1e100]*5
 for b in (b0,b1):
  d=B+(b-B)*(4*cs[1]/(R+2))/J if row==0 else B+I('1.6' if row<3 else '1.8')*(b-B)
  assert d.lo>0 and d.hi<I('.725').lo
  eps=k*(b1-b0)**2/4
  for y in (R,I(3),I(4)):
   knot=y is R;r=x+y;t=r*r;D=(r+2)/4;W=D**13
   N=sum((cs[j]*(x if knot else r-R)**j*D**(12-j) for j in range(13)),P())-k*(b-b0)*D**12
   V=D*N.diff()-3*N
   g0=J/(R*R) if knot else I('.008863696823876' if y.lo==3*S else '.000267660451530')
   F0=tau if knot else I('.97070911346511' if y.lo==3*S else '.998866015710215')
   cc=[g0,-y*g0]
   for i in range(2,20):cc.append((-y*cc[-1]-cc[-2])/i)
   G=P(cc);e=I('1e-10')*x*x if knot else P('1e-10')
   L=r**3*(G-e);integral=(r*r*G).integ();Z=J+d*((P() if knot else P(tau-F0))-integral)+eps+e
   a=(t-3)*D*N+r*V+lam*W*L*(t-16)
   p=t*(W*Z+b*D*N)-24*lam*r*W*L
   f=t*(W*L+D*N-r*V)-lam*t*W*L*(8+t)
   disc=4*a*f-p*p
   if knot:
    if row==0:
     cells=[('-.129493','-.01','disc'),('-.01','.01','zero'),('.01','.596','disc')]
    else:cells=[(str(Fraction(str(h.lo/S))-Fraction('1.804493')),last,'h'),(last,'.01','disc'),('.01','.596','disc')]
   elif y.lo==3*S:cells=[('-.60','.50','disc')]
   else:cells=[('-.50','.60','disc')]
   for lo,hi,kind in cells:
    mins[0]=min(mins[0],bern(a,lo,hi))
    if kind=='disc':mins[1]=min(mins[1],bern(disc,lo,hi))
    elif kind=='h':
     mins[2]=min(mins[2],bern(2*h*a-p,lo,hi));mins[3]=min(mins[3],bern(h*h*a-h*p+f,lo,hi))
    else:
     E=r*r*a-r*p+f
     assert all(z.lo<=0<=z.hi for z in E.a[:2]),E.a[:2]
     # These two coefficients vanish identically for all exact R,J,tau:
     # Y(R)=0 and d=B+(b-B)Y'(R)/J. Remove analytically before enclosure.
     mins[2]=min(mins[2],bern(p-2*r*a,lo,hi));mins[4]=min(mins[4],bern(P(E.a[2:]),lo,hi))
 print('G073 row',row+1,'min a,disc,slope,Eh,Er/x2',mins,flush=True)

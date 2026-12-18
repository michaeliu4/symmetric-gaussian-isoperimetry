from sympy.polys.rings import ring
from sympy.polys.domains import QQ as Q
from fractions import Fraction as F
from functools import lru_cache
from math import comb
R,z,t,a,l=ring('z,t,a,l',Q)
def q(x):return Q.convert(F(str(x)))
@lru_cache(None)
def wt(i,n,j,L,H):
 return sum(comb(i,k)*L**(i-k)*(H-L)**k*Q(comb(j,k),comb(n,k)) for k in range(min(i,j)+1))
def cert(B,ran):
 v=dict(B);D=B.degrees()
 for i in reversed(range(4)):
  L,H=map(q,ran[i]);w={}
  for m,c in v.items():
   for j in range(D[i]+1):
    n=m[:i]+(j,)+m[i+1:]
    w[n]=w.get(n,0)+c*wt(m[i],D[i],j,L,H)
  v=w
 return min(v.values()),min(c for m,c in v.items() if m[1]>=0),min((c,m) for m,c in v.items())[1]


# Direct two-way scalar receipt, x>=.74, with conservative d^2 endpoints.
J=28*(1+t)-q('1/15')/q(.00288)
assert q(.19)*q(.24180)**2+q(.011) > (1-q(.2819))**2*q(1.302)/q(31.46)
assert q(.2819)**2<q(1.7)*q(.04675)
for lo,hi in [(0,.5),(.5,1),(1,1.4),(1.4,1.8),(1.8,2),(2,2.2),(2.2,2.4)]:
 w=q(1.61)+q(2.38)*(t*t-1)+q(3.8)*(t-1)**2*(1+t)
 charge=q(.02)*(t-1)**4 if lo>=1 else 0
 for D in [q(.24180)**2,q(.741802)**2]:
  R0=(q(.19)*J-t*t*(1+t))*D+J*(charge+q(.011))
  R1=R0-J*q(.04)**2*(1/q(.16675)-w)
  c0=cert(R0,[(0,1),(lo,hi),(0,1),(0,1)])[0]
  c1=cert(R1,[(0,1),(lo,hi),(0,1),(0,1)])[0]
  assert c0>0 and c1>0,(lo,hi,c0,c1)
  print(lo,hi,float(c0),float(c1))

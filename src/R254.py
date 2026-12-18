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


for zL,zH in [(.65,.75),(.75,.80),(.80,.85),(.85,.90)]:
 for lo,hi,b0,b1 in [(.11,.2,1.33,0),(.2,.20125,1.325,.28),(.20125,.21,1.315,.49),(.21,.2175,1.291,.95),(.2175,.225,1.256,1.35),(.225,.23375,1.207,1.8),(.23375,.25,1.23,2.18)]:
  M=q(b0)-q(b1)*(4*a-q(.78 if lo==.2 else .90 if lo>=.225 else lo*4))
  U=q(.605)+q(1.25)*(q(.8)-z)+(a-q(.20) if lo<.20 else 0)
  T=M*M*U-a*z*(3*M-2*z*z)
  B=T*T*(M-a*a)-(M-2*a*a)**2*(M-z*z)**3
  print(zL,lo,*[float(cert(P2,[(zL,zH),(0,1),(lo,hi),(0,1)])[0]) for P2 in [T,B]])
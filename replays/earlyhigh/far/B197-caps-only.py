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


for zL,zH in [(.25,.45),(.45,.58),(.58,.65),(.65,.752)]:
 for aL,aH,M in [(.125,.20,q(1.302)+0*a),(.20,.213,q(1.302)+0*a),(.213,.221,q(1.291)-q(.95)*(a/q(.25342)-q(.84))),(.221,.229,q(1.256)-q(1.35)*(a/q(.25342)-q(.87))),(.229,.25,q(1.207)-q(1.8)*(a/q(.25342)-q(.90)))]:
  U=q(.607)+q(1.24)*(q(.8)-z)+(a-q(.20) if aL<.20 and zL>=.65 else 0) if zL>=.65 else q(.830)-q(.85)*(z-q(.60))+((a-q(.20)) if aL<.20 and zL>=.58 else 0)
  T=M*M*U-a*z*(3*M-2*z*z)
  B=T*T*(M-a*a)-(M-2*a*a)**2*(M-z*z)**3
  CC=[cert(P2,[(zL,zH),(0,1),(aL,aH),(0,1)])[0] for P2 in [T,B]]
  assert min(CC)>0, (zL,aL,CC)
  print(zL,aL,*map(float,CC))

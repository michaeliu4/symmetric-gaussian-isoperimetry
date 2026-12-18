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
 for aL,aH,M in [(.125,.20,q(1.302)+0*a),(.20,.213,q(1.302)+0*a),(.213,.221,q(1.291)-q(.95)*(a/q(.25342)-q(.84))),(.221,.229,q(1.256)-q(1.35)*(a/q(.25342)-q(.87))),(.229,.25,q(1.207)-q(1.8)*(a/q(.25342)-q(.90)))]:
  U=q(.608)+q(1.24)*(q(.8)-z)+(a-q(.20) if aL<.20 and zL>=.65 else 0) if zL>=.65 else q(.830)-q(.85)*(z-q(.60))+((a-q(.20)) if aL<.20 and zL>=.58 else 0)
  if zL>=.80 and aL>=.213: U=q(.605)+q(1.29)*(q(.80)-z)
  if zL>=.80 and aL>=.221: U=q(.602)+q(1.29)*(q(.80)-z)-q(.57)*(a-q(.221))
  if zL>=.80 and aL>=.229: U=q(.594)+q(1.34)*(q(.80)-z)-q(1.29)*(a-q(.229))
  T=M*M*U-a*z*(3*M-2*z*z)
  B=T*T*(M-a*a)-(M-2*a*a)**2*(M-z*z)**3
  CC=[cert(P2,[(zL,zH),(0,1),(aL,aH),(0,1)])[0] for P2 in [T,B]]
  assert min(CC)>0, (zL,aL,CC)
  print(zL,aL,*map(float,CC))

for A,M,J,U in [
 (.201,1.302,1.31,.59660),(.205,1.298,1.32,.60032),(.21124,1.294,1.32,.60574),(.21429,1.28571,1.33,.60690),(.21727,1.27453,1.33,.60612),(.22039,1.26284,1.34,.60604),(.22296,1.24278,1.35,.60218)]:
 M=q(M)
 U=q(U)+q(J)*(q(.8)-z)
 T=M*M*U-a*z*(3*M-2*z*z)
 B=T*T*(M-a*a)-(M-2*a*a)**2*(M-z*z)**3
 mn=min(cert(P2,[(l/100,(l+1)/100),(0,1),(.14,A),(0,1)])[0] for l in range(80,90) for P2 in [T,B])
 print(A,float(mn))
 assert mn>0

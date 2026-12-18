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
 return min(v.values()),min(c for m,c in v.items() if m[1]>=2),min((c,m) for m,c in v.items())[1]
def poly(x,pure=False):
 u=(z-q(.2))/q(.76)
 r=R.one if pure else u*u*(1+(q(.18)+q(.4)*u+q(.3)*u**4)*(1-u))
 w=t*t;L=q(1.10);A=q(.111);m=q(.54);b=q(.22)
 j=(l*l+q(.0065))/q(1.82)
 I=q(1.06)*q(.623)**2/q(1.58)
 fL=l-q(.17965)*w
 hL=q(.68)*t
 pL=j+(q(.2079)+I-j)*q(.65)*t**3
 fH=q(.345)*w+q(.735)
 hH=q(.68)
 pH=q(.735)**2+q(.193)*w
 f=r*fL+(1-r)*fH
 h=r*hL+(1-r)*hH
 p=r*pL+(1-r)*pH-q(.12)*r*(1-r)*w
 V=q(1.55)*w**4-h*h*w*(w*(1-w*w)+b*x/(1-b*L))
 V-=(1-w*w+b*x*w)*p
 V+=(1-w*w)*(f*f-q(.49)**2*w*w)
 if not pure:
  V+=2*w*w*(f-m*(z+q(.0484)*w))**2
  V-=q(.528)*w*(q(.96)-z)*(x*z-a)
 V-=q(.05016)*w*(1-x)
 V-=A*w*w*(1-L*w)+q(.11)*w**3+q(.003)*w*(1+w)*(1-q(.896)*w)**2
 return V
for d,(lo,hi,c) in enumerate([(.2,.4,.85),(.4,.50,.77),(.5,.60,.69),(.6,.96,.69),(.96,1,.69)]):
 X=1-q(c)*((z if hi<=.6 else q(.6))-a)**2
 for x in [X,R.zero,R(q(.38))]+([R.one] if d==0 else []):
  P=poly(x,d==4)
  L=[cert(P,[(lo,hi if x!=R.one else lo),T,(.1,.22),(.65,.65)]) for T in [(0,.25),(.25,.5)]]
  print(d,int(bool(x)),P.degrees(),[(float(u),float(v),w) for u,v,w in L])

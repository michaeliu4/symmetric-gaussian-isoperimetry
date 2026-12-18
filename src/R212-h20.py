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

def poly(x,pure=False,tr=0):
 u=(z-q(.2))/q(.76)
 r=R.one if pure else u*u*(1+(q(.18)+q(.4)*u+q(.3)*u**4)*(1-u))
 s=t;L=q(2.1);A=q(.169);m=q(.514);b=q(.2)
 j=(q(.65)**2+q(.0065))/q(1.82)
 fL=q(.65)*s-q(.17965)
 hL=q(.469)-q(.084)*(s-q(2.5))
 pL=j*s*s+q(.21)*(q(1.18)+q(.086)*(s-q(2.5)))-q(.26)*(q(.277)-q(.156)*(s-q(2.5)))
 fH=q(.345)+q(.735)*s
 hH=q(.68)
 pH=q(.735)**2*s*s+q(.192)*s
 f=r*fL+(1-r)*fH
 h=r*hL+(1-r)*hH
 p=r*pL+(1-r)*pH-q(.12)*r*(1-r)*s
 V=q(1.705)-h*h*(s*s-1+b*x*s**3/(1-b*L))
 V-=(s*s-1+b*x*s)*p
 V+=(s*s-1)*(f*f-q(.49)**2)
 if not pure:
  V+=2*(f-m*(s*z+q(.04)))**2
  V-=q(.48)*s**3*(q(.96)-z)*(x*z-a)
 V-=q(.19)*(x*x-q(.30)*x+q(.05))+q(.097)+q(.0102)*s**3
 V-=A*s*(s-L*(4-x)/3) if tr else 0
 V-=q(.02)*(s-1)**4 if tr<2 else q(.11)*s
 V-=q(.003)*(1+s)*(s-q(.9))**2
 return V
for d,(lo,hi,U) in enumerate([(.2,.5,1-q(1.05)*(z-a)**2),(.5,.7,q(.82)-q(.88)*(z-q(.6))-q(.68)*(q(.2)-a)),(.7,.96,q(.545)-q(1.27)*(z-q(.85))-q(.95)*(q(.2)-a)),(.96,.96,q(.545)-q(1.27)*q(.11)-q(.95)*(q(.2)-a))]):
 if d<3:
  M=q(1.33)
  T=M*M*U-a*z*(3*M-2*z*z)
  B=T*T*(M-a*a)-(M-2*a*a)**2*(M-z*z)**3
  print('X',d,*[float(cert(P2,[(lo,hi),(0,1),(.075,.20),(0,1)])[0]) for P2 in [T,B]])
 for xx in [U,R.zero]+([R.one] if d==0 else []):
  for tr,ts in [(0,(2.5,2.85)),(1,(2.5,2.85)),(2,(2.85,4))]:
   V=poly(xx,d==3,tr)
   L=cert(V,[(lo,lo if xx==R.one else hi),ts,(.075,.2),(.63,.66)])
   print(d,int(bool(xx)),tr,V.degrees(),float(L[0]),L[2])

from fractions import Fraction as F
from math import comb
def bound(k,sign,U):
 H=F(U)
 rlo,rhi=(F('1.4142135'),F('1.4142136')) if k==2 else (F(int(k**.5) or 1),)*2
 if k==0: Y,Z=F('.08'),-F('.58')
 else: Y,Z=(-k-F('.06')*rlo if sign==1 else k+F('.08')*rhi),-F('.08')*k
 # use even Taylor in Y*t+Z*t², integrating triangular expansion
 vals=[F() for _ in range(601)]
 for d in range(601):
  vals[d]=sum(F(comb(k,j)*sign**j,d+j+1) * H**(d+j+1) for j in range(k+1))
 ans=F()
 for m in range(301):
  T=F(1)
  for j in range(m+1):
   ans+=T*Y**(m-j)*Z**j*vals[m+j]
   T=T*(m-j)/(j+1)
  for d in range(m,601):vals[d]/=(m+1)
 return F('1.6')*(F('.67') if sign==1 else F('.495'))*((ans+(H/F(10**100) if sign<0 else 0))*rhi + (F('.00001') if H>1 else 0))
for row in [(0,-1,12),(16,1,3),(16,-1,1),(4,1,6),(4,-1,1),(2,1,9),(2,-1,1),(1,1,12)]:print(row,float(bound(*row)))

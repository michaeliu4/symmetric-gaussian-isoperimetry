from sympy.polys.rings import ring
from sympy.polys.domains import QQ as Q
from flint import fmpq
from fractions import Fraction as _Fraction
def F(n=0,d=None):
 if d is not None:return fmpq(n,d)
 if isinstance(n,fmpq):return n
 if isinstance(n,str):
  t=_Fraction(n);return fmpq(t.numerator,t.denominator)
 return fmpq(n)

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

def poly(x,pure=False,tr=0,k=0,hh=.70,mode=0):
 u=(z-q(.25))/q(.71)
 r=R.one if pure else u*u*(1+(q(.18)+q(.4)*u+q(.3)*u**4)*(1-u))
 s=t;L=q(1);A=q(.08);m=q(.515);b=q(.254)
 j=(q(.65)**2+q(.0065))/q(1.82)
 fL=q(.65)*s-q(.17965)
 hL=q(.469)+q(hSlope)*(q(2.5)-s)
 pL=j*s*s+q(.21)*(q(1.18)+q(.084)*(s-q(2.5)))-q(.26)*(q(.277)-q(.155)*(s-q(2.5)))
 if k:pL-=q(.053)
 fH=q(.3133)+q(.735)*s
 hH=q(1.28)-q(.35)*(s-q(.125)*s*s)
 pH=q(.735)**2*s*s+q(.10933)*s
 f=r*fL+(1-r)*fH
 h=r*hL+(1-r)*hH
 p=r*pL+(1-r)*pH-(q(.20)-q(.08)*r)*r*(1-r)*s
 V=q(lowY if k<2 else highY)+q(.03)*(f-q(.49))-h*h*(s*s-1+b*x*s**3/(1-b*L))
 V-=(s*s-1+b*x*s)*p
 V+=(s*s-1)*(f*f-q(.49)**2)
 if d in (2,3):V+=q(.00999)*q(.67)*s*(s*s-1)
 if not pure:
  V+=2*(f-m*(s*z+q(.064516)))**2
  V-=q(.6096)*s**3*(q(.96)-z)*(x*z-a)
 V-=(q(.042)-(z-q(.03))**2/q(31.46) if d!=4 else q(.042)) if mode==0 else q(.048)*s*s*(x-q(.25))**2
 V-=0+(q(.075)*(1-x) if (d==0 and k==2) else q(.0166))*s**3
 V-=A*s*(s-L*(4-x)/3) if tr else 0
 V-=q(.003)*(1+s)*(s-q(.88))**2
 return V

for s0,lowY,highY,hSlope in [(2.4,1.704,1.806,.140)]:
 vals=[]
 assert q(.469)**10*q(2.5)**7 >= q(.89)**10
 assert (q(.469)+q(hSlope)*(q(2.5)-q(s0)))**10*q(s0)**7 >= q(.89)**10
 for d,(lo,hi,U) in enumerate([(.25,.5,1-q(1)*(z-a)**2),(.5,.7,q(.838)-q(.87)*(z-q(.6))-q(.72)*(q(.22)-a)),(.7,.96,q(.566)-q(1.24)*(z-q(.85))-q(.975)*(q(.22)-a)),(.96,.96,q(.566)-q(1.24)*q(.11)-q(.975)*(q(.22)-a)),(.25,.25,R.one)]):
  if d<3:
   M=q(1.33)
   T=M*M*U-a*z*(3*M-2*z*z)
   B=T*T*(M-a*a)-(M-2*a*a)**2*(M-z*z)**3
   if d==0:
    B,rem=divmod(B,(z-a)**2)
    assert not rem
   cc=[cert(P2,[(lo,hi),(0,1),(.125,.2535),(0,1)])[0] for P2 in [T,B]]
   assert cc[0]>0 and cc[1]>=0, (d,cc)
   print('X',d,*map(float,cc))
  for mode in (0,1):
   for k,XX in enumerate([[R.zero,R(q(.38))],[R(q(.38)),R(q(.50))],[R(q(.50)),U]]):
    C=[cert(poly(x,d==3,1,k,.679,mode),[(lo,hi),(s0,2.5),(.125,.2535),(.63,.66)]) for x in XX]
    assert min(v[0] for v in C)>0, (d,k,mode,C)
    vals.append(min((float(v[0]),d,k,mode,i) for i,v in enumerate(C)))


 print("lowest tensor Bernstein rows (s0=2.4)", sorted(vals)[:6],flush=True)

from flint import fmpq
from fractions import Fraction as _Fraction
def F(n=0,d=None):
 if d is not None:return fmpq(n,d)
 if isinstance(n,fmpq):return n
 if isinstance(n,str):
  t=_Fraction(n);return fmpq(t.numerator,t.denominator)
 return fmpq(n)

from math import comb
def bound(k,sign,U):
 H=F(U)
 rlo,rhi=(F('1.4142135'),F('1.4142136')) if k==2 else (F('1.7320508'),F('1.7320509')) if k==3 else (F(int(k**.5) or 1),)*2
 if k==0: Y,Z=F('.106'),-F('.5868')
 else: Y,Z=(-k-F('.1045')*rlo if sign==1 else k+F('.106')*rhi),-F('.0868')*k
 # use even Taylor in Y*t+Z*t², integrating triangular expansion
 vals=[F() for _ in range(601)]
 for d in range(601):
  vals[d]=sum(F(comb(k,j)*sign**j,d+j+1) * H**(d+j+1) for j in range(k+1))
 # Exact rearrangement of the same total-degree-300 Taylor polynomial:
 # sum_{r+j<=300} Y^r Z^j t^(r+2j)/(r! j!).
 yc=[F(1)];zc=[F(1)]
 for m in range(1,301):yc.append(yc[-1]*Y/m);zc.append(zc[-1]*Z/m)
 ans=sum(yc[r]*zc[j]*vals[r+2*j] for r in range(301) for j in range(301-r))
 return F(5,3)*(F('.697') if sign==1 else F('.445'))*((ans+(H/F(10**100) if sign<0 else 0))*rhi + (F('.00001') if H>1 else 0))
bounds={}
for row in [(0,-1,12),(16,1,3),(16,-1,1),(4,1,6),(4,-1,1),(2,1,9),(2,-1,1),(1,1,12),(1,-1,1),(3,1,7),(3,-1,1)]:
 bounds[row[:2]]=bound(*row)
 print(row,float(bounds[row[:2]]))
for lo,hi in [(0,16),(16,4)]:
 assert bounds[lo,-1]+bounds[hi,1] < F('2.296')
for k in [1,2,3,4]:
 assert bounds[k,1]+bounds[k,-1] < F('2.194')

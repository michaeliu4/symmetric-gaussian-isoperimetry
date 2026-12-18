# V247. Low-support complement of two adjacent knots by V245 with V246 signed drift.
from functools import cache
from fractions import Fraction as _Fraction
from flint import fmpq as _fmpq
def R(x=0,y=None):
 if y is not None:return _fmpq(x,y)
 if isinstance(x,_fmpq):return x
 z=_Fraction(x)
 return _fmpq(z.numerator,z.denominator)

from math import isqrt
@cache
def q(x): return R(str(x))
def sqrup(x): return R(1+isqrt(int(x*10**24)),10**12)
def check(a,b,p,t,m,B,U,V,J0,L=0,q=q,sqrup=sqrup):
 # [a,b] for L, [p,t] for support, [m,B] for b_pressure/a_support
 emx=min(q(.11083),q(.34098)**2/m**2)
 Emax=min(q(.235),(11+m)*q(.34098)**2/m**2-1)
 Emax=min(Emax,q(17.5)*max(q(.3329)-q(.340976)/B,q(.3159)-q(.322843)/B))
 D=1+Emax+b-p*p
 if D<0:return 1,1
 D0=max(q(0),(10+B)*q(.3176)**2/B**2-1)+1+a-t*t
 D0=max(q(0),D0)
 s=q(.90)
 rl=1+min(m*a,B*a)/4;ru=1+max(m*b,B*b)/4
 h0=1/t**2-t/rl**3;h1=1/p**2-p/ru**3
 z0=max(q(0),p/ru**2-1/p,1/t-t/rl**2)/2
 v=s-1/rl**2;w=s-1/ru**2;R0=max(-v,w)
 aa=max(q(0),a);bb=max(q(0),b)
 Rho=(q(5)/8)**3
 T=min(a-Rho*aa**4,b-Rho*bb**4)
 J=min(b-Rho*aa**4,q(.757))
 x=max(-a,0);y=max(-b,0)
 u0=q(.39108)+q(.0874)/t-q(.02908)/J0
 R1=q(.17)-min(q(.46),D*t**4/rl**6)*J0
 if R1<=0 or u0<=0:return -1,-1
 d=q(.02908)/u0
 x0=max(q(0),rl-t);x1=max(q(0),ru-p)
 Dr0=q(1.7)*x0*p*p;Dr1=q(1.7)*x1*t*t
 dc=a/emx-max(m*(t-1),B*(t-1)) if t<1 else a/emx-B*(t-1)
 De=q(.85)*min(dc*x0*x0,dc*x1*x1)
 if L:
  # V244: U=t, V=s (no projected expansion)
  R=R1; Mi=q(1.05); kap=q(1.375)
  h=max(-h0,h1)
  de=d*h*h*t*t
  vv=U-de
  ul=V+min(D*vv,D0*vv); ur=V+max(D*vv,D0*vv)
  S=R+ul-V;S1=R+ur-V
  if S<=0:return -1,-1
  wl=min(v*p*p,v*t*t);wu=max(w*p*p,w*t*t)
  A0=q(1.15)-d*s*s*t**6*q(2.223)**2+R+min(p*p*vv,t*t*vv)*R/(S1 if vv>=0 else S)
  rx=max(abs(R-wl),abs(R-wu))
  A=A0-rx*rx/(S+V);Ap=A0-rx*rx/(R+V)
  if min(A,Ap)<=0:return -1,-1
  ylo=kap-B/(2*p);yhi=kap-m/(2*t)
  jl=kap*U-max(vv*B/(2*p),vv*m/(2*t))
  jh=kap*U-min(vv*B/(2*p),vv*m/(2*t))
  gl=m/(2*t*t);gu=B/(2*p*p)
  pl=min(m*h0,B*h0)/2;pu=max(m*h1,B*h1)/2
  bl=pl-max(ur*gl,ur*gu);bu=pu-min(ul*gl,ul*gu)
  zl=min((R-wl)*bl,(R-wu)*bl,(R-wl)*bu,(R-wu)*bu)
  zu=max((R-wl)*bl,(R-wu)*bl,(R-wl)*bu,(R-wu)*bu)
  wlo=1/t**2-s*t**3+v+q(.15)*h0; whi=1/p**2-s*p**3+w+q(.15)*h1
  c0=Dr0+min(m*wlo,B*wlo)+q(.64)*min(T*p**3,T*t**3)+2*d*s*min(p**4*h0,t**4*h0)-2*max(zu/(S+V),zu/(S1+V))-2*R*max(p*jh/S,t*jh/S,p*jh/S1,t*jh/S1)
  c1=Dr1+max(m*whi,B*whi)+q(.64)*max(J*p**3,J*t**3)+2*d*s*max(p**4*h1,t**4*h1)-2*min(zl/(S+V),zl/(S1+V))-2*R*min(p*jl/S,t*jl/S,p*jl/S1,t*jl/S1)
  cost=min(ul*gl*gl,ul*gu*gu)-max(bl*bl,bu*bu)/(S+V)+U*max(q(0),ylo,-yhi)**2-U*Mi**2-de*(B/(2*p))**2-D*max(jl*jl,jh*jh)/S-q(.85)*max(pl*pl,pu*pu)
  L0=a-2*(t-1);L1=b-2*(p-1)
  YT=min(T*L0,T*L1,J*L0,J*L1)
  F=2/emx-B/p
  j=8+B*Emax/p
  v=max(aa,min(bb,j/F))
  Q=F*v*v-2*j*v-16*(1+Emax-p*p)
  E=De+q(.85)*F*z0*z0+q(.16)*min(m*p*YT,B*t*YT)
  E+=Rho*q(.16)*min(p*p*aa**3*Q,t*t*bb**3*Q)-q(.021)*max(a*a,b*b)+min(D*cost,D0*cost)-V*Mi**2
  return min(A,Ap),4*A*E-max(c0*c0,c1*c1)*D
 c=(B*(1-U))**2/(4*R1)
 K=s*(1-V)
 A=q(1.15)+2*(1-U)*min(v*p*p,v*t*t)-((1-U)*R0*t*t)**2/R1-d*K*K*t**6*q(2.223)**2
 P=t*t*(q(2.1)*U*R0+q(1.1115)*B*s*V)
 if v>=0 and U*V>0:
  P=t*t*sqrup((q(2.1)*U*R0)**2+(q(1.1115)*B*s*V)**2+q(.4356)*U*R0*B*s*V)
 l0=m*(q(.15)+U)+(1-U)**2*min(v*p*p*m,v*t*t*B)/R1+2*d*K*p**4
 l1=B*(q(.15)+U)+(1-U)**2*max(w*t*t*B,w*p*p*m)/R1+2*d*K*t**4
 C0=p/ru**3-K*t**3+(1-U)*v
 C1=t/rl**3-K*p**3+(1-U)*w
 c0=Dr0+min(m*C0,B*C0)+q(.64)*min(T*p**3,T*t**3)+min(h0*l0,h0*l1,h1*l0,h1*l1)
 c1=Dr1+max(m*C1,B*C1)+q(.64)*max(J*p**3,J*t**3)+max(h0*l0,h0*l1,h1*l0,h1*l1)
 h=max(-h0,h1)
 cost=U*min(h0*m*m/t**2,h0*B*B/p**2)/2-h*h*(c+d*t*t*q(2.381)**2+q(.2125)*B*B)
 L0=a-2*(t-1);L1=b-2*(p-1)
 YT=min(T*L0,T*L1,J*L0,J*L1)
 F=2/emx-B/p
 j=8+B*Emax/p
 v=max(aa,min(bb,j/F))
 Q=F*v*v-2*j*v-16*(1+Emax-p*p)
 E=De+q(.85)*F*z0*z0+min(D*cost,D0*cost)+q(.16)*min(m*p*YT,B*t*YT)
 E+=Rho*q(.16)*min(p*p*aa**3*Q,t*t*bb**3*Q)-q(.021)*max(a*a,b*b)-q(1.05)*B*U*h*sqrup(D)
 Z=max(-c0,c1)*sqrup(D); G=P+Z; H=4*A*E-G*G
 if A<=0 or H>q(.00001) or Z<=0: return A,H
 w0=h*h*d*t*t*(q(2.381)**2-1/q(2.223)**2)
 E1=4*A*(min(D*(cost+w0),D0*(cost+w0))-min(D*cost,D0*cost))
 A1=d*K*K*t**6*(q(2.223)**2-1/q(2.381)**2)
 return A,H+min(E1,Z*G*G*A1/(A*Z+G*A1))

LAST=None
def run(a,b,p,t,m,B,U,V,J0,Y,dep=0):
 global LAST
 params=[(U,V,J0,Y)]
 if dep>=5:
  if t>=q(.72) and p<=q(1.3):
   params+=[(q(u),q(z),q(j),1) for u,z,j in [(0,0,.14),(.018,0,.12),(.05,0,.13),(.085,0,.115),(.13,0,.12),(.16,0,.13),(.22,0,.13),(.26,0,.16),(.34,0,.17),(.45,0,.19),(.57,0,.21),(.06,.03,.14),(.16,.05,.15),(.08,.07,.17)]]
  params+=[(q(u),0,q(j),0) for u,j in [(0,.13),(0,.18),(.10,.25),(.18,.24),(.3,.21),(.4,.20),(.6,.19),(.9,.23),(1,.26)]]
 if LAST is not None: params.insert(0,LAST)
 Z=tuple(map(float,(a,b,p,t,m,B)))
 for param in params:
  # Float merely proposes a witness; acceptance always requires both exact signs.
  H,G=check(*Z,*map(float,param),q=float,sqrup=lambda z:z**.5)
  if min(H,G)<.000008:continue
  A,J=check(a,b,p,t,m,B,*param)
  assert not isinstance(A,float) and not isinstance(J,float), (A,J)
  if A>q(.00001) and J>q(.00001):
   LAST=param
   return 1,dep,A,J
 assert dep<35, [float(x) for x in (a,b,p,t,m,B,U,V)]
 if (b-a)>2*(t-p):
  i=(a+b)/2; lhs=(a,i,p,t);rhs=(i,b,p,t)
 else:
  i=(p+t)/2;lhs=(a,b,p,i);rhs=(a,b,i,t)
 y,z=[run(*box,m,B,U,V,J0,Y,dep+1) for box in (lhs,rhs)]
 return y[0]+z[0],max(y[1],z[1]),min(y[2],z[2]),min(y[3],z[3])
rows=[[-.16,0,.347,.83,.7,0,.195,0],[-.16,0,.83,.95,.01,0,.2,0],[0,1.60,.347,.83,.85,0,.20,0],[0,1.60,.83,.90,.10,0,.15,1],[0,.25,.90,.95,.024,0,.14,1]]
cuts=[1.022,1.043,1.052,1.061,1.067,1.074,1.085,1.10,1.125,1.16,1.191]
for row in rows:
 a,b,p,t,u,v,j,y=row
 for m,B in zip(cuts,cuts[1:]):
  n,l,A,J=run(*map(q,[a,b,p,t,m,B,u,v,j,y]));print(a,p,m,n,l,float(A),float(J))

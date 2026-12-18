# V242. k=14, d=14–16, common analytic pressure field
from fractions import Fraction
from flint import fmpq as R
from math import isqrt
def q(x):
 v=Fraction(str(x)); return R(v.numerator,v.denominator)
def sqrup(x): return R(1+isqrt(int(x*10**24)),10**12)
def check(a,b,p,t,m,B,U,V,J0):
 # [a,b] for L, [p,t] for support, [m,B] for b_pressure/a_support
 emx=min(q(.07136),q(.2714)**2/m**2)
 Emax=min(q(.158),(16+m)*q(.2714)**2/m**2-1)
 Emax=min(Emax,q(24.39)*(q(.26711)-q(.26824)/B))
 D=1+Emax+b-p*p
 if D<0:return 1,1
 D0=max(0,(14+B)*q(.26824)**2/B**2-1)+1+a-t*t
 D0=max(q(0),D0)
 s=q(0.9)
 rl=1+min(m*a,B*a)/4;ru=1+max(m*b,B*b)/4
 h0=1/t**2-t/rl**3;h1=1/p**2-p/ru**3
 z0=max(q(0),p/ru**2-1/p,1/t-t/rl**2)/2
 assert isinstance(z0,R)
 v=s-1/rl**2;w=s-1/ru**2;R0=max(-v,w)
 aa=max(0,a);bb=max(0,b)
 Rho=(q(5)/6)**4
 T=min(a-Rho*aa**5,b-Rho*bb**5)
 J=min(b-Rho*aa**5,q(.643))
 x=max(-a,0);y=max(-b,0)
 u0=q(.3944)+q(.0665)/t-q(.01842)/J0
 R1=q(.17)-min(q(.403),D*t**4/rl**6)*J0
 if R1<=0 or u0<=0:return -1,-1
 d=q(.01842)/u0
 c=(B*(1-U))**2/(4*R1)
 K=s*(1-V)
 A=q(1.15)+2*(1-U)*min(v*p*p,v*t*t)-((1-U)*R0*t*t)**2/R1-d*K*K*t**6*q(2.25)**2
 P=t*t*(q(1.96)*U*R0+q(1.125)*B*s*V)
 if v>=0 and U*V>0:
  P=t*t*sqrup((q(1.96)*U*R0)**2+(q(1.125)*B*s*V)**2+q(.20)*U*R0*B*s*V)
 l0=m*(q(.15)+U)+(1-U)**2*min(v*p*p*m,v*t*t*B)/R1+2*d*K*p**4
 l1=B*(q(.15)+U)+(1-U)**2*max(w*t*t*B,w*p*p*m)/R1+2*d*K*t**4
 C0=p/ru**3-K*t**3+(1-U)*v
 C1=t/rl**3-K*p**3+(1-U)*w
 c0=min(m*C0,B*C0)+q(.68)*min(T*p**3,T*t**3)+min(h0*l0,h0*l1,h1*l0,h1*l1)
 c1=max(m*C1,B*C1)+q(.68)*max(J*p**3,J*t**3)+max(h0*l0,h0*l1,h1*l0,h1*l1)
 h=max(-h0,h1)
 cost=U*min(h0*m*m/t**2,h0*B*B/p**2)/2-h*h*(c+d*t*t*q(2.21)**2+q(.2125)*B*B)
 L0=a-2*(t-1);L1=b-2*(p-1)
 YT=min(T*L0,T*L1,J*L0,J*L1)
 F=2/emx-B/p
 j=10+B*Emax/p
 v=max(aa,min(bb,j/F))
 Q=F*v*v-2*j*v-20*(1+Emax-p*p)
 E=q(.85)*F*z0*z0+min(D*cost,D0*cost)+q(.17)*min(m*p*YT,B*t*YT)
 E+=Rho*q(.17)*min(p*p*aa**4*Q,t*t*bb**4*Q)-q(.013)*max(a*a,b*b)-q(.98)*B*U*h*sqrup(D)
 Z=max(-c0,c1)*sqrup(D); G=P+Z; H=4*A*E-G*G
 assert all(isinstance(v,R) for v in (emx,Emax,D,D0,rl,ru,h0,h1,z0,A,P,c0,c1,cost,E,Z,G,H)), [(n,type(v).__name__) for n,v in locals().items() if isinstance(v,float)]
 if A<=0 or H>q(.00001) or Z<=0: return A,H
 w0=h*h*d*t*t*(q(2.21)**2-1/q(2.25)**2)
 E1=4*A*(min(D*(cost+w0),D0*(cost+w0))-min(D*cost,D0*cost))
 A1=d*K*K*t**6*(q(2.25)**2-1/q(2.21)**2)
 out=H+min(E1,Z*G*G*A1/(A*Z+G*A1))
 assert isinstance(out,R)
 return A,out
def run(a,b,p,t,m,B,U,V,J0,dep=0):
 params=[(U,V,J0)]

 if dep>6: 
  params += [(q(u),q(v),q(j)) for u,v,j in ([(.25,0,.14),(.15,0,.105),(.55,0,.16),(.38,.3,.18),(.68,.62,.23),(.72,1,.23)] if p>=q(.9) else [(1,0,.24),(.6,0,.17)])]
 for param in params:
  A,J=check(a,b,p,t,m,B,*param)
  if A>q(.00001) and J>q(.00001):return 1,dep,A,J
 assert dep<31, [float(x) for x in (a,b,p,t,m,B,U,V,A,J)]
 if (b-a)>2*(t-p):
  i=(a+b)/2; lhs=(a,i,p,t);rhs=(i,b,p,t)
 else:
  i=(p+t)/2;lhs=(a,b,p,i);rhs=(a,b,i,t)
 y,z=[run(*box,m,B,U,V,J0,dep+1) for box in (lhs,rhs)]
 return y[0]+z[0],max(y[1],z[1]),min(y[2],z[2]),min(y[3],z[3])




rows=[[-1.04,0,.357,.83,.60,0,.14],[-1.04,-.28,.83,.94,0,0,.15],[0,1.20,.357,.83,1,0,.23],
[.35,1.20,.83,1.015,.60,0,.14],[.50,1.20,1.015,1.15,.20,0,.115],[.35,1.20,1.15,1.26,.25,.12,.17],[.35,1.20,1.26,1.54,.40,.40,.20]]
cuts=[1.004,1.03,1.055,1.095]
for row in rows:
 a,b,p,t,u,v,j=row
 for m,B in zip(cuts,cuts[1:]):
  n,l,A,J=run(*map(q,[a,b,p,t,m,B,u,v,j]));print(p,m,n,l,float(A),float(J))

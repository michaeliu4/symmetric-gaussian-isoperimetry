from proposal_screen import get as _proposal_get
screen=_proposal_get('V219')
# V219 k15, n=16–20; signed support proof with taper L^5
from exact_rational import Rational as R
from math import isqrt
def q(x): return R(str(x))
def sqrup(x): return R(1+isqrt(int(x*10**24)),10**12)
def check(a,b,p,t,m,B,U,V,J0):
 # [a,b] for L, [p,t] for support, [m,B] for b_pressure/a_support
 emx=min(q(.06663),q(.26195)**2/m**2)
 Emax=min(q(.20),(19+m)*q(.26195)**2/m**2-1)
 Emax=min(Emax,q(3.6)*(q(.2581)*B/q(.2591)-1))
 D=1+Emax+b-p*p
 if D<0:return 1,1
 D0=max(0,(15+B)*q(.2591)**2/B**2-1)+1+a-t*t
 D0=max(0,D0)
 s=q(0.9)
 rl=1+min(m*a,B*a)/4;ru=1+max(m*b,B*b)/4
 h0=1/t**2-t/rl**3;h1=1/p**2-p/ru**3
 z0=max(q(0),p/ru**2-1/p,1/t-t/rl**2)/2
 v=s-1/rl**2;w=s-1/ru**2;R0=max(-v,w)
 aa=max(0,a);bb=max(0,b)
 Rho=(q(5)/6)**4
 T=min(a-Rho*aa**5,b-Rho*bb**5)
 J=min(b-Rho*aa**5,q(.643))
 x=max(-a,0);y=max(-b,0)
 u0=q(.35705)+q(.0576)/t-q(.01716)/J0+q(.0575)*y*y-q(.0295)*x**4-q(.0443)*max(q(1.2)-p*p,0)*(a<0)
 R1=q(.17)+q(.166)*y*y-q(.0083)*y**4-min(q(.44),D*t**4/rl**6)*J0
 if R1<=0 or u0<=0:return -1,-1
 d=q(.01716)/u0
 c=(B*(1-U))**2/(4*R1)
 K=s*(1-V)
 A=q(1.15)+2*(1-U)*min(v*p*p,v*t*t)-((1-U)*R0*t*t)**2/R1-d*K*K*t**6*q(2.46)**2
 P=t*t*(q(2.75)*U*R0+q(1.23)*B*s*V)
 if v>=0 and U*V>0:
  P=t*t*sqrup((q(2.75)*U*R0)**2+(q(1.23)*B*s*V)**2+q(.68)*U*R0*B*s*V)
 l0=m*(q(.15)+U)+(1-U)**2*min(v*p*p*m,v*t*t*B)/R1+2*d*K*p**4
 l1=B*(q(.15)+U)+(1-U)**2*max(w*t*t*B,w*p*p*m)/R1+2*d*K*t**4
 C0=p/ru**3-K*t**3+(1-U)*v
 C1=t/rl**3-K*p**3+(1-U)*w
 c0=min(m*C0,B*C0)+q(.68)*min(T*p**3,T*t**3)+min(h0*l0,h0*l1,h1*l0,h1*l1)
 c1=max(m*C1,B*C1)+q(.68)*max(J*p**3,J*t**3)+max(h0*l0,h0*l1,h1*l0,h1*l1)
 h=max(-h0,h1)
 cost=U*min(h0*m*m/t**2,h0*B*B/p**2)/2-h*h*(c+d*t*t*q(2.78)**2+q(.2125)*B*B)
 L0=a-2*(t-1);L1=b-2*(p-1)
 YT=min(T*L0,T*L1,J*L0,J*L1)
 F=2/emx-B/p
 j=10+B*Emax/p
 v=max(aa,min(bb,j/F))
 Q=F*v*v-2*j*v-20*(1+Emax-p*p)
 E=q(.85)*F*z0*z0+min(D*cost,D0*cost)+q(.17)*min(m*p*YT,B*t*YT)
 E+=Rho*q(.17)*min(p*p*aa**4*Q,t*t*bb**4*Q)-q(.018)*max(a*a,b*b)-q(1.375)*B*U*h*sqrup(D)
 Z=max(-c0,c1)*sqrup(D); G=P+Z; H=4*A*E-G*G
 if A<=0 or H>q(.00001) or Z<=0: return A,H
 w0=h*h*d*t*t*(q(2.78)**2-1/q(2.46)**2)
 E1=4*A*(min(D*(cost+w0),D0*(cost+w0))-min(D*cost,D0*cost))
 A1=d*K*K*t**6*(q(2.46)**2-1/q(2.78)**2)
 return A,H+min(E1,Z*G*G*A1/(A*Z+G*A1))
def run(a,b,p,t,m,B,U,V,J0,dep=0):
 params=[(U,V,J0)]
 if a>=0 and p>=q(1.15) and dep>5:
  params+=[(0,q(v),q(j)) for v,j in [(.075,.19),(.12,.18),(.18,.17),(.235,.17),(.29,.17)]]
  params+=[(q(.19),q(.19),q(.18)),(q(.75),1,q(.145))]
 if a>=0 and p>=q(1.14) and dep>5:params+=[(q(.38),q(.39),q(.25)),(q(.14),q(.318),q(.18)),(q(.05),q(.26),q(.22)),(q(.23),q(.30),q(.15))]
 if a>=0 and p>=q(.94) and dep>4:params+=[(q(u),0,q(j)) for u,j in [(.205,.125),(.29,.14),(.38,.17),(.064,.126),(.50,.22)]]
 for param in params:
  H,G=screen(*map(float,(a,b,p,t,m,B)),*map(float,param))
  if min(H,G)<.000009:continue
  A,J=check(a,b,p,t,m,B,*param)
  if A>q(.00001) and J>q(.00001):return 1,dep,A,J
 assert dep<31, [float(x) for x in (a,b,p,t,m,B,U,V,A,J)]
 if (b-a)>2*(t-p):
  i=(a+b)/2; lhs=(a,i,p,t);rhs=(i,b,p,t)
 else:
  i=(p+t)/2;lhs=(a,b,p,i);rhs=(a,b,i,t)
 y,z=[run(*box,m,B,U,V,J0,dep+1) for box in (lhs,rhs)]
 return y[0]+z[0],max(y[1],z[1]),min(y[2],z[2]),min(y[3],z[3])



rows=[[-1.12,0,.298,.68,1,0,.26],[-1.12,0,.68,.755,.46,0,.26],[-1.12,0,.755,.83,.18,0,.26],[-1.12,-.28,.83,.960,0,0,.29],[0,1.20,.298,.83,1,0,.25],
[.35,1.2,.83,.97,.56,0,.22],[.35,1.2,.97,1.015,.25,0,.15],[.50,1.2,1.015,1.15,.15,0,.145],[.35,1.2,1.15,1.25,.05,.15,.2],[.35,1.2,1.25,1.40,.25,.32,.19],[.35,1.2,1.40,1.55,.56,.55,.19]]
cuts=[1.003,1.02,1.03,1.04,1.05,1.06,1.07,1.08,1.09,1.10,1.12,1.14,1.18]
for row in rows:
 a,b,p,t,u,v,j=row
 for m,B in zip(cuts,cuts[1:]):
  n,l,A,J=run(*map(q,[a,b,p,t,m,B,u,v,j]));print(p,m,n,l,float(A),float(J))


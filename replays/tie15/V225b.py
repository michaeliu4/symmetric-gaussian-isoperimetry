from proposal_screen import get as _proposal_get
screen=_proposal_get('V225b')
# V225b k15 n=26–29, negative exception
from exact_rational import Rational as R
from math import isqrt
from functools import cache
@cache
def q(x): return R(str(x))
def sqrup(x): return R(1+isqrt(int(x*10**24)),10**12)
def check(a,b,p,t,m,B,U,V,J0,Y=0,b0=0,mu=0,q=q,sqrup=sqrup):
 # [a,b] for L, [p,t] for support, [m,B] for b_pressure/a_support
 Uh=Y if Y else U
 emx=min(q(.04976),q(.26195)**2/m**2)
 Emax=max(min(q(cost),(di+m)*q(.26195)**2/m**2-1) for di,cost,ai in [(25,.3024,.22306),(26,.3105,.21952),(27,.3186,.21619),(28,.3257,.21296)] if q(.2591)<=q(ai)*B) if B>=q(1.162) else q(.3024)
 D=1+Emax+b-p*p
 if D<0:return 1,1
 D0=max(0,(25+B)*q(.2591)**2/B**2-1)+1+a-t*t
 D0=max(0,D0)
 s=q(0.9)
 rl=1+min(m*a,B*a)/4;ru=1+max(m*b,B*b)/4
 h0=1/t**2-t/rl**3;h1=1/p**2-p/ru**3
 z0=max(q(0),p/ru**2-1/p,1/t-t/rl**2)/2
 v=s-1/rl**2;w=s-1/ru**2;R0=max(-v,w)
 aa=max(0,a);bb=max(0,b)
 Rho=(q(10)/13)**4
 T=min(a-Rho*aa**5,b-Rho*bb**5)
 J=min(b-Rho*aa**5,q(.696))
 x=max(-a,0);y=max(-b,0)
 u0=q(.31638)+q(.0504)/t-q(.01716)/J0+q(.83)*(q(.778)*q(.33)*y*y-q(3.561)*q(.33)**2*x**4-(1-q(.33)*y*y)*emx*(q(1.32)*B*x*max(0,1-p)+q(2.64)*D)*(a<0))
 R1=q(.17)+q(.5478)*y*y-q(.090387)*y**4-min(q(.44),D*t**4/rl**6)*J0
 if R1<=0 or u0<=0:return -1,-1
 d=q(.01716)/u0
 c=(B*(1-Uh))**2/(4*R1)
 K=s*(1-V)
 A=q(1.15)+2*(1-U)*min(v*p*p,v*t*t)-((1-U)*R0*t*t)**2/R1-d*K*K*t**6*q(2.47)**2
 P=t*t*(q(3.52)*U*R0+q(1.235)*B*s*V)
 if v>=0 and U*V>0:
  P=t*t*sqrup((q(3.52)*U*R0)**2+(q(1.235)*B*s*V)**2+q(.68)*U*R0*B*s*V)

 if v>=0 and U*V>0:
  r=q(.30);kap=q(1.94);kap2=q(1.235);ep=q(.34)/2
  co1=q(1.76)**2+(kap*r)**2/(1-r*r)
  co2=kap2**2/(1-r*r);co3=2*(1-(1-r)*(1-ep)-r*kap*kap2/(1-r*r))
  P=min(P,t*t*sqrup(max(co1*u*u+co2*l*l+co3*l*u for u in (2*U*v,2*U*w) for l in (m*s*V,B*s*V))))
 uvw=v
 l0=m*(q(.15)+Uh)+(1-U)*(1-Uh)*min(v*p*p*m,v*t*t*B)/R1+2*d*K*p**4
 l1=B*(q(.15)+Uh)+(1-U)*(1-Uh)*max(w*t*t*B,w*p*p*m)/R1+2*d*K*t**4
 C0=p/ru**3-K*t**3+(1-U)*v
 C1=t/rl**3-K*p**3+(1-U)*w
 c0=min(m*C0,B*C0)+q(0.84)*min(T*p**3,T*t**3)+min(h0*l0,h0*l1,h1*l0,h1*l1)
 c1=max(m*C1,B*C1)+q(0.84)*max(J*p**3,J*t**3)+max(h0*l0,h0*l1,h1*l0,h1*l1)
 h=max(-h0,h1)
 cost=Uh*min(h0*m*m/t**2,h0*B*B/p**2)/2-h*h*(c+d*t*t*q(3.40)**2+q(.2125)*B*B)
 L0=a-2*(t-1);L1=b-2*(p-1)
 YT=min(T*L0,T*L1,J*L0,J*L1)
 F=2/emx-B/p
 j=10+B*Emax/p
 v=max(aa,min(bb,j/F))
 Q=F*v*v-2*j*v-20*(1+Emax-p*p)
 E=q(.85)*F*z0*z0+min(D*cost,D0*cost)+q(.21)*min(m*p*YT,B*t*YT)
 E+=Rho*q(.21)*min(p*p*aa**4*Q,t*t*bb**4*Q)-min(q(.048),q(.06435)*Emax*B**4)*max(a*a,b*b)-q(1.76)*B*Uh*h*sqrup(D)
 Z=max(-c0,c1)*sqrup(D); G=P+Z; H=4*A*E-G*G
 if A<=0 or H>q(.00001) or Z<=0: return A,H
 w0=h*h*d*t*t*(q(3.40)**2-1/q(2.47)**2)
 E1=4*A*(min(D*(cost+w0),D0*(cost+w0))-min(D*cost,D0*cost))
 A1=d*K*K*t**6*(q(2.47)**2-1/q(3.40)**2)
 return A,max(H,4*A*E-G*G+min(E1,Z*G*G*A1/(A*Z+G*A1)))
def run(a,b,p,t,m,B,U,V,J0,dep=0):
 params=[(U,V,J0,0)]
 if dep>=3:
  params+=[(U,0,q(j),0) for j in [.12,.16,.22,.25,.3,.4,.6,.8,1,1.5,2,4,10]]
  params+=[(q(u),0,q(j),0) for u,j in [(.71,.21),(.71,.28),(.71,.42),(.75,.34),(.83,.25),(.74,.15),(.75,.17),(.72,.66)]]
  params+=[(q(.71),0,q(j),q(uh)) for uh in (.5,.3,.1,.001,.85,1) for j in (.19,.27,.47,.9)]
  if a>=q(-.12):params+=[(q(u),0,q(j),0) for u,j in [(.3,.25),(.49,.21),(.1,.18),(.69,.15),(0,.24)]]
 # Floats only propose a choice. Every accepted sign is exact.
 Fbox=tuple(map(float,(a,b,p,t,m,B)))
 for param in params:
  H,G=screen(*Fbox,*map(float,param))
  if min(H,G)<.000009:continue
  A,J=check(a,b,p,t,m,B,*param)
  if A>q(.00001) and J>q(.00001):return 1,dep,A,J
 assert dep<31, [float(x) for x in (a,b,p,t,m,B,U,V)]
 if (b-a)>2*(t-p):
  i=(a+b)/2; lhs=(a,i,p,t);rhs=(i,b,p,t)
 else:
  i=(p+t)/2;lhs=(a,b,p,i);rhs=(a,b,i,t)
 y,z=[run(*box,m,B,U,V,J0,dep+1) for box in (lhs,rhs)]
 return y[0]+z[0],max(y[1],z[1]),min(y[2],z[2]),min(y[3],z[3])



rows=[[-1.265,0,.249,.65,1,0,.26],[-.40,0,.65,.72,.71,0,.26],[-.12,0,.72,.83,.37,0,.22]]
cuts=[1.16,1.175,1.19,1.20,1.21,1.22,1.23,1.24,1.26,1.29,1.315,1.345]
for row in rows:
 a,b,p,t,u,v,j=row
 for m,B in zip(cuts,cuts[1:]):
  n,l,A,J=run(*map(q,[a,b,p,t,m,B,u,v,j]));print(p,m,n,l,float(A),float(J),flush=True)


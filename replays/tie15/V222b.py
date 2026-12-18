from proposal_screen import get as _proposal_get
screen=_proposal_get('V222b')
# V222 k15 n=21–25; signed support proof with taper L^5
from exact_rational import Rational as R
from math import isqrt
from functools import cache
@cache
def q(x): return R(str(x))
def sqrup(x): return R(1+isqrt(int(x*10**24)),10**12)
def check(a,b,p,t,m,B,U,V,J0,Y=0,b0=0,mu=0,q=q,sqrup=sqrup):
 # [a,b] for L, [p,t] for support, [m,B] for b_pressure/a_support
 emx=min(q(.057),q(.26195)**2/m**2)
 Emax=max(min(q(cost),(di+m)*q(.26195)**2/m**2-1) for di,cost,ai in [(20,.202,.2386),(21,.226,.2354),(22,.250,.2324),(23,.265,.2288),(24,.284,.2259)] if q(.2591)<=q(ai)*B)
 D=1+Emax+b-p*p
 if D<0:return 1,1
 D0=max(0,(20+B)*q(.2591)**2/B**2-1)+1+a-t*t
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
 u0=q(.34045)+q(.0524)/t-q(.01716)/J0+q(.18226)*y*y-q(.26572)*x**4-q(.11355)*max(q(1.30)-p*p,0)*(a<0)
 u0=max(u0,q(.34045)+q(.0524)/t-q(.01716)/J0+q(.18226)*y*y-q(.26572)*x**4-q(.83)*(1-q(.30)*y*y)*emx*(q(1.2)*B*x*max(0,1-p)+q(2.4)*D))
 R1=q(.17)+q(.498)*y*y-q(.0747)*y**4-min(q(.44),D*t**4/rl**6)*J0
 if R1<=0 or u0<=0:return -1,-1
 d=q(.01716)/u0
 c=(B*(1-U))**2/(4*R1)
 K=s*(1-V)
 A=q(1.15)+2*(1-U)*min(v*p*p,v*t*t)-((1-U)*R0*t*t)**2/R1-d*K*K*t**6*q(2.44)**2
 P=t*t*(q(3.24)*U*R0+q(1.22)*B*s*V)
 if v>=0 and U*V>0:
  P=t*t*sqrup((q(3.24)*U*R0)**2+(q(1.22)*B*s*V)**2+q(1.20)*U*R0*B*s*V)

 if v>=0 and U*V>0:
  r=q(.30);kap=q(1.685);kap2=q(1.22);ep=q(.6)/2
  co1=q(1.64)**2+(kap*r)**2/(1-r*r)
  co2=kap2**2/(1-r*r);co3=2*(1-(1-r)*(1-ep)-r*kap*kap2/(1-r*r))
  P=min(P,t*t*sqrup(max(co1*u*u+co2*l*l+co3*l*u for u in (2*U*v,2*U*w) for l in (m*s*V,B*s*V))))
 uvw=v
 l0=m*(q(.15)+U)+(1-U)**2*min(v*p*p*m,v*t*t*B)/R1+2*d*K*p**4
 l1=B*(q(.15)+U)+(1-U)**2*max(w*t*t*B,w*p*p*m)/R1+2*d*K*t**4
 C0=p/ru**3-K*t**3+(1-U)*v
 C1=t/rl**3-K*p**3+(1-U)*w
 c0=min(m*C0,B*C0)+q(0.76)*min(T*p**3,T*t**3)+min(h0*l0,h0*l1,h1*l0,h1*l1)
 c1=max(m*C1,B*C1)+q(0.76)*max(J*p**3,J*t**3)+max(h0*l0,h0*l1,h1*l0,h1*l1)
 h=max(-h0,h1)
 cost=U*min(h0*m*m/t**2,h0*B*B/p**2)/2-h*h*(c+d*t*t*q(3.06)**2+q(.2125)*B*B)
 L0=a-2*(t-1);L1=b-2*(p-1)
 YT=min(T*L0,T*L1,J*L0,J*L1)
 F=2/emx-B/p
 j=10+B*Emax/p
 v=max(aa,min(bb,j/F))
 Q=F*v*v-2*j*v-20*(1+Emax-p*p)
 E=q(.85)*F*z0*z0+min(D*cost,D0*cost)+q(0.19)*min(m*p*YT,B*t*YT)
 E+=Rho*q(0.19)*min(p*p*aa**4*Q,t*t*bb**4*Q)-q(.039)*max(a*a,b*b)-q(1.62)*B*U*h*sqrup(D)
 if a<q(-.15) and U==V==Y==0 and c0>0 and A>0:
  u=B/(2*p)-q(.4098);Y0=min((c0+c1)/(p+t),max(0,(p*c1-2*A*u)/(p*p+A*D/R1)))
  E-=D*Y0*(max(0,u)+Y0*D/(4*R1))
  c0-=Y0*t;c1-=Y0*p
 if Y>0:
  if R1<=Y*D:return -1,-1
  g=q(1.685);g0=g-B/(2*p);g1=g-m/(2*t);T0=Y*R1/(R1-Y*D)
  if b0>0:
   u=B/(2*p)-q(.4098)
   E-=D*b0*(max(0,u)+b0*D/(4*R1))
   c0-=b0*t;c1-=b0*p;g0-=b0*D/(2*R1);g1-=b0*D0/(2*R1)
   if g0<=0:return -1,-1
  A+=Y*p*p;c0-=2*Y*t*g1;c1-=2*Y*p*g0;E+=D*(Y*g0*g0-T0*q(1.64)**2)
 if mu>0:
  if U!=0 or V!=0 or not Y or b0:return -1,-1
  hlow=1-Y*D/R1;xi1=m/(2*t)+Y*D0*g0/R1;xi2=B/(2*p)+Y*D*g1/R1
  inv=q(2.44);kap=q(1.685)
  E0=2*mu*p*hlow/inv-mu**2*D/R1
  left=d*K*K*p**6-E0
  A+=E0*inv*inv+min(0,left)*(inv*inv-1/q(3.06)**2)
  c0+=2*mu*(xi1*inv-1);c1+=2*mu*(xi2*inv-1)
  Z=max(-c0,c1)*sqrup(D)
  total=4*mu*mu*D*(q(1.64)**2+xi2**2);P=sqrup(total*(inv*inv-1/q(3.06)**2))
  if not total or A<=0 or E<=0:return -1,-1
  cf=4*E*max(0,left)/total-1
  y0=Z/cf if cf*P>Z else P
  return A,4*A*E-Z*Z+y0*(cf*y0-2*Z)
 Z=max(-c0,c1)*sqrup(D); G=P+Z; H=4*A*E-G*G
 if A<=0 or H>q(.00001) or Z<=0: return A,H
 if E>0 and (U or V):
  a1=2*U*R0;be=B*s*V
  norm=t**4*((a1*q(3.06)/q(2.44))**2+be**2+2*a1*be*(1/q(2.44)**2 if uvw>=0 else q(3.06)/q(2.44)))
  if norm>0:
   cf=4*E*d*K*K*p**6/norm-1
   y0=Z/cf if cf*P>Z else P
   Hnew=4*A*E-Z*Z+y0*(cf*y0-2*Z)
   H=max(H,Hnew)
 w0=h*h*d*t*t*(q(3.06)**2-1/q(2.44)**2)
 E1=4*A*(min(D*(cost+w0),D0*(cost+w0))-min(D*cost,D0*cost))
 A1=d*K*K*t**6*(q(2.44)**2-1/q(3.06)**2)
 return A,max(H,4*A*E-G*G+min(E1,Z*G*G*A1/(A*Z+G*A1)))
def run(a,b,p,t,m,B,U,V,J0,dep=0):
 params=[(U,V,J0,0)]
 if a<q(-.19) and p>=q(.785) and dep>=5:
  params+=[(0,0,q(.22),q(y),q(b0)) for y,b0 in [(.024,.11),(.044,.095),(.059,.074),(.075,.044),(.085,.012)]]
 if a < q(-.40) and p>q(.68) and dep>=4:params+=[(q(.54),0,q(.29),0),(q(.29),0,q(.30),0)]
 if a < q(-.75) and dep>=4:params+=[(1,0,q(v),0) for v in (.5,1,2,5,12)]
 if a < q(-.10) and p>=q(.69) and dep>=5:
  params+= [(0,0,q(.20),0),(0,0,q(.235),0),(0,0,q(.225),q(.045)),(0,0,q(.26),q(.072)),(0,0,q(.255),q(.1)),(0,0,q(.31),q(.14)),(0,0,q(.40),q(.25)),(q(.16),0,q(.32),q(.10)),(q(.14),0,q(.42),q(.4)),(q(.39),0,q(.3),q(.05))]
 if a<q(-.2) and p>q(.60) and dep>=4:
  params+=[(0,0,q(j),q(y),0,q(mu)) for j,y,mu in [(.18,.035,.006),(.195,.043,.007),(.20,.048,.008),(.21,.058,.008),(.195,.060,.006),(.20,.060,.0035),(.21,.055,.011),(.215,.075,.013),(.22,.077,.011),(.23,.080,.012),(.21,.079,.010),(.227,.083,.015),(.242,.086,.014),(.255,.088,.016),(.23,.093,.018),(.20,.09,.017),(.23,.10,.0155),(.21,.10,.015),(.235,.105,.0135),(.25,.101,.015),(.285,.11,.020),(.21,.14,.017),(.2,.11,.018),(.21,.16,.016),(.23,.14,.019),(.25,.19,.018),(.28,.26,.025),(.26,.1,.022),(.26,.4,.017),(.24,.58,.02)]]
 if p<q(.72) and dep>=5:params+=[(1,0,q(v),0) for v in (.20,.35,.43,.55)]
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



rows=[[-1.252,0,0.270,0.68,1,0,0.26],[-1.252,0,0.68,0.755,0.46,0,0.26],[-1.252,0,0.755,0.808,0.23,0,0.264],[-1.252,0,0.808,0.82,0.125,0,0.26],[-1.252,-0.20,0.82,0.834,0.09,0,0.264],[-1.252,-0.20,0.834,0.849,0.04,0,0.26],[-1.252,-0.20,0.849,1.05,0.009,0,0.31],[-1.252,0,0.82,0.83,0.09,0,0.27]]
cuts=[1.085,1.095,1.105,1.115,1.125,1.135,1.14,1.145,1.147,1.149,1.151,1.153,1.155,1.157,1.159,1.161,1.163,1.165,1.167,1.169,1.171,1.173,1.175,1.177,1.18,1.185,1.19,1.195,1.205,1.215,1.225,1.235,1.245,1.255,1.265,1.28]
for row in rows:
 a,b,p,t,u,v,j=row
 for m,B in zip(cuts,cuts[1:]):
  n,l,A,J=run(*map(q,[a,b,p,t,m,B,u,v,j]));print(p,m,n,l,float(A),float(J),flush=True)


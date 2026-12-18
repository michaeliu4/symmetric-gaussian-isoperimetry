from proposal_screen import get as _proposal_get
screen=_proposal_get('V222a')
# V222a k15 (positive L; x=y=0 throughout) n=21–25; signed support proof with taper L^5
from exact_rational import Rational as R
from math import isqrt
from functools import cache
@cache
def q(x): return R(str(x))
def sqrup(x): return R(1+isqrt(int(x*10**24)),10**12)
def check(a,b,p,t,m,B,U,V,J0,Y=0,b0=0,q=q,sqrup=sqrup):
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
 u0=q(.34045)+q(.0524)/t-q(.01716)/J0+q(.15189)*y*y-q(.18453)*x**4-q(.0947)*max(q(1.30)-p*p,0)*(a<0)
 R1=q(.17)+q(.415)*y*y-q(.051875)*y**4-min(q(.44),D*t**4/rl**6)*J0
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
 upgraded=False
 if Y<0:
  upgraded=True
  T1=d*h*h*t*t
  if T1*D>=R1:return -1,-1
  te=T1*R1/(R1-T1*D)
  costN=cost+T1*(q(3.06)**2-q(1.62)**2)
  E+=min(D*costN,D0*costN)-min(D*cost,D0*cost)-D*te*(B/(2*p))**2
  A-=te*t*t;c0-=te*B;c1-=te*m
  if A<=0:return -1,-1
  L0=B/(2*p)-q(.4098)*(R1-T1*D)/R1
  b1=max(0,min((c0+c1)/(p+t),(p*c1-2*A*L0)/(p*p+A*D/R1)))
  c0-=b1*t;c1-=b1*p
  E-=D*b1*(max(0,L0)+b1*D/(4*R1))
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
 if upgraded:return A,H
 w0=h*h*d*t*t*(q(3.06)**2-1/q(2.44)**2)
 E1=4*A*(min(D*(cost+w0),D0*(cost+w0))-min(D*cost,D0*cost))
 A1=d*K*K*t**6*(q(2.44)**2-1/q(3.06)**2)
 return A,max(H,4*A*E-G*G+min(E1,Z*G*G*A1/(A*Z+G*A1)))

# A quick floating screen only proposes a test. No branch is ever accepted
# until the original routine, with exact Fraction arithmetic, verifies it.
def run(a,b,p,t,m,B,U,V,J0,dep=0):
 params=[(U,V,J0,0)]
 if p>=q(.84) and p<=q(1.16) and dep>=4:
  params+=[(q(u),0,q(j),-1) for u,j in [(.1,.106),(.17,.102),(.16,.110),(.2,.1),(.10,.11),(.18,.108),(.25,.108),(.32,.10),(.40,.10),(.45,.12),(.55,.11),(.10,.14),(.2,.132),(.04,.156),(.30,.125),(.39,.125),(.15,.145),(.02,.186),(.48,.12)]]
  params+=[(0,0,q(j),-1) for j in [.16,.20,.235]]
  params+=[(q(.7),1,q(.09),0)]
 if a>=0 and p>=q(1.15) and dep>5:
  params+=[(0,q(v),q(j),0) for v,j in [(.075,.19),(.12,.18),(.18,.17),(.235,.17),(.29,.17)]]
  params+=[(q(.19),q(.19),q(.18),0),(q(.75),1,q(.145),0)]
 if a>=0 and p>=q(1.14) and dep>5:params+=[(q(.38),q(.39),q(.25),0),(q(.14),q(.318),q(.18),0),(q(.05),q(.26),q(.22),0),(q(.23),q(.30),q(.15),0)]
 if p>=q(1.15) and dep>=5:
  params+=[(q(u),q(v),q(j),0) for u,v,j in [(0,.001,.22),(.08,.02,.195),(.2,.033,.172),(.25,.08,.16),(.3,.10,.17),(.48,.20,.155),(.52,.34,.16),(.67,.5,.12)]]
 Z=tuple(map(float,(a,b,p,t,m,B)))
 for param in params:
  H,G=screen(*Z,*map(float,param))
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



rows=[[0,1.2,0.270,0.74,1,0,0.25],[0,1.2,0.74,0.83,0.59,0,0.25],[0.28,1.2,0.82,0.978,0.56,0,0.25],[0.28,1.2,0.978,1.015,0.25,0,0.15],[0.5,1.2,1.015,1.038,0.16,0,0.14],[0.5,0.681,1.038,1.065,0.12,0,0.15],[0.681,1.2,1.038,1.065,0.33,0,0.18],[0.5,0.672,1.065,1.152,0.03,0,0.145],[0.672,0.82,1.065,1.152,0.205,0,0.155],[0.82,1.2,1.065,1.152,0.29,0,0.2],[0.28,0.5,1.15,1.19,0,0.074,0.22],[0.5,0.67,1.152,1.19,0.05,0.073,0.18],[0.67,0.82,1.152,1.19,0.29,0.113,0.18],[0.82,1.2,1.152,1.19,0.5,0.203,0.2],[0.28,0.5,1.19,1.22,0,0.16,0.24],[0.5,0.67,1.19,1.228,0.04,0.15,0.19],[0.67,0.77,1.19,1.228,0.29,0.13,0.18],[0.77,1.2,1.19,1.228,0.5,0.203,0.22],[0.5,0.635,1.228,1.265,0.12,0.25,0.22],[0.635,0.765,1.228,1.265,0.245,0.24,0.18],[0.765,0.82,1.228,1.348,0.4,0.35,0.19],[0.82,1.2,1.228,1.32,0.56,0.381,0.18],[0.28,0.5,1.22,1.272,0,0.26,0.3],[0.5,0.635,1.265,1.348,0.12,0.352,0.23],[0.635,0.765,1.265,1.348,0.245,0.353,0.18],[0.28,0.5,1.272,1.348,0,0.39,0.29],[0.82,1.2,1.32,1.409,0.48,0.518,0.18],[0.5,0.82,1.348,1.462,0.34,0.53,0.22],[0.82,1.2,1.409,1.586,0.61,0.73,0.21]]
cuts=[1.085,1.095,1.1005,1.105,1.11,1.1145,1.119,1.124,1.128,1.132,1.136,1.140,1.143,1.1465,1.150,1.153,1.157,1.161,1.165,1.17,1.18,1.19,1.20,1.215,1.23,1.25,1.28]
for row in rows:
 a,b,p,t,u,v,j=row
 for m,B in zip(cuts,cuts[1:]):
  n,l,A,J=run(*map(q,[a,b,p,t,m,B,u,v,j]));print(p,m,n,l,float(A),float(J),flush=True)


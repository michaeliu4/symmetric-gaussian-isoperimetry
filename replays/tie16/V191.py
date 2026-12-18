# V191 exact n18 exceptional and short-support signs. stdlib Python 3.
from fractions import Fraction as R
from math import isqrt
def q(a):return R(str(a))
def sqroot(a):return R(1+isqrt(int(a*10**24)),10**12)
def check(a,b,p,t,U,V):
 # L in [a,b], support [p,t], B in [1,B].
 B=q(1.081);s=q(.88);d=q(.0721)
 D=q(1.082)+b-p*p
 if D<0: return (1,1)
 D0=max(0,1+a-t*t)
 rl=1+a/4;rh=1+B*b/4
 Rc=max(q(.082),q(.17)-t**4*D/(4*rl**6))
 c=B**2*(1-U)**2/(4*Rc)
 hl=1/t**2-t/rl**3; hh=1/p**2-p/rh**3
 z=max(0,p/rh**2-1/p,1/t-t/rl**2)/2
 th=s-rl**-2; TH=s-rh**-2
 tap=min(a-a**4,b-b**4)
 TAP=min(b-a**4,q(.473))
 K=(1-V)*s
 A=q(1.15)+(1-U)*2*th*p*p-c*4*TH**2*t**4-d*K**2*t**6*q(2.26)**2
 P=t*t*(q(2.42)*U*TH+q(1.17)*B*s*V)
 def lo(x): return min(x,B*x)
 def hi(x): return max(x,B*x)
 m0=q(.15)+U+4*c*th*p*p/B+2*d*K*p**4
 m1=B*(q(.15)+U)+4*c*TH*t*t+2*d*K*t**4
 corr0=min(hl*m0,hl*m1);corr1=max(hh*m0,hh*m1)
 cl=lo(p/rh**3-K*t**3+(1-U)*th)+q(.68)*p**3*tap+corr0
 ch=hi(t/rl**3-K*p**3+(1-U)*TH)+q(.68)*t**3*TAP+corr1
 h=max(abs(hl),abs(hh))
 eD=min(hl,hl*B*B)*U/(2*(t*t if hl>=0 else p*p))-h*h*(c+d*t*t*q(2.49)**2+q(.85)*B*B/4)-q(.17)*16*t*t*b**3
 mix=a-2*(t-1)
 E=q(.85)*(q(33.22)-B/p)*z*z+min(D*eD,D0*eD)+q(.17)*min(p*tap*mix,B*t*TAP*mix)
 E+=q(.17)*p*p*a**4*((q(33.22)-B/p)*a-2*B*q(.082)/p)-q(.018)*b*b-q(1.21)*B*U*h*sqroot(D)
 return A,4*A*E-(P+max(abs(cl),abs(ch))*sqroot(D))**2
def run(a,b,p,t,U,V,dep=0):
 A,J=check(a,b,p,t,U,V)
 if A>q(.0001) and J>q(.0001):return 1,dep,A,J
 assert dep<20, [float(x) for x in (a,b,p,t,U,V,A,J)]
 if (b-a)>2*(t-p):
  m=(a+b)/2; lhs=(a,m,p,t);rhs=(m,b,p,t)
 else:
  m=(p+t)/2;lhs=(a,b,p,m);rhs=(a,b,m,t)
 y,z=[run(*box,U,V,dep+1) for box in (lhs,rhs)]
 return y[0]+z[0],max(y[1],z[1]),min(y[2],z[2]),min(y[3],z[3])
for a,b,u,v in [(.82,.99,.53,0),(.99,1.11,.25,0),(1.11,1.19,.5,0),(1.19,1.26,.53,.245),(1.26,1.445,.70,.53)]:
 n,d,A,J=run(q(.5),q(1),q(a),q(b),q(u),q(v))
 print(a,b,n,d,float(A),float(J))


# Short-support reciprocals. Python 3, stdlib
from fractions import Fraction as R
from math import isqrt
def q(a): return R(str(a))
def sqrtup(a): return R(1+isqrt(int(a*10**24)),10**12)
def check(a,b,p,t):
 # L=[a,b], support=[p,t]
 D=q(1.082)+b-p*p
 if D<0:return 1,1
 D0=max(0,1+a-t*t)
 B=q(1.081);s=q(.88);d=q(.0721)
 rl=1+min(a,B*a)/4;rh=1+max(b,B*b)/4
 il=1-(t/rl)**3;ih=1-(p/rh)**3
 if il<0:return -1,-1
 jl=1-(t/rl)**2
 P=2*q(1.21)*t**3*max(abs(s-rl**-2),abs(s-rh**-2))
 A=q(1.15)-d*s*s*t**6*q(2.26)**2
 tl=min(a-max(0,a)**4,b-max(0,b)**4);th=min(q(.473),b-max(0,a)**4)
 cl=1+q(.15)*il+t**5*(q(.68)*tl-s*B)+2*d*s*p**4*il
 ch=B*(1+q(.15)*ih)+p**5*(q(.68)*th-s)+2*d*s*t**4*ih
 # coefficient (1/2 I-.2125 I²) increases on [0,1]
 K=il*(q(.5)-q(.2125)*il)/t**2-(d*q(2.49)**2*ih*ih+q(2.72)*t**4*max(0,b)**3)
 z=a-2*(t-1);Z=b-2*(p-1)
 T=min(tl*z,tl*Z,th*z,th*Z)
 W=(q(33.22)-B/p)*a-2*B*q(.082)/p
 E=q(.85)/4*(q(33.22)-B/p)*jl**2+min(D0*K,D*K)+q(.17)*min(p**3*T,B*t**3*T)
 E+=q(.17)*min(p**4*max(0,a)**4*W,t**4*max(0,b)**4*W)-q(.018)*t*t*max(a*a,b*b)-q(1.21)*B*ih*sqrtup(D)
 return A,4*A*E-(P+max(abs(cl),abs(ch))*sqrtup(D)/p)**2
def run(a,b,p,t,dep=0):
 A,J=check(a,b,p,t)
 if A>q(.0001) and J>q(.0001): return 1,dep,A,J
 assert dep<25,[float(x) for x in (a,b,p,t,A,J)]
 if b-a>3*(t-p):
  m=(a+b)/2; lhs=(a,m,p,t);rhs=(m,b,p,t)
 else:
  m=(p+t)/2;lhs=(a,b,p,m);rhs=(a,b,m,t)
 y,z=[run(*box,dep+1) for box in (lhs,rhs)]
 return y[0]+z[0],max(y[1],z[1]),min(y[2],z[2]),min(y[3],z[3])
for a,b in [(-1.015,0),(0,.5),(.5,1)]:
 n,d,A,J=run(q(a),q(b),q(.26),q(.82))
 print(a,b,n,d,float(A),float(J))
n,d,A,J=run(q(.38),q(.5),q(.82),q(.91));print(n,d,float(A),float(J))

# V189 Exact short-support signs. Python 3, stdlib
from fractions import Fraction as R
from math import isqrt
def q(a): return R(str(a))
def sqrtup(a): return R(1+isqrt(int(a*10**24)),10**12)
def check(a,b,p,t):
 # L=[a,b], support=[p,t]
 D=q(1.041)+b-p*p
 if D<0:return 1,1
 D0=max(0,1+a-t*t)
 B=q(1.05);s=q(.88);d=q(.082)
 rl=1+min(a,B*a)/4;rh=1+max(b,B*b)/4
 il=1-(t/rl)**3;ih=1-(p/rh)**3
 if il<0:return -1,-1
 jl=1-(t/rl)**2
 P=2*q(1.03)*t**3*max(abs(s-rl**-2),abs(s-rh**-2))
 A=q(1.15)-d*s*s*t**6*q(2.2)**2
 tl=a-max(0,a)**4;th=b-max(0,b)**4
 cl=1+q(.15)*il+t**5*(q(.68)*tl-s*B)+2*d*s*p**4*il
 ch=B*(1+q(.15)*ih)+p**5*(q(.68)*th-s)+2*d*s*t**4*ih
 # coefficient (1/2 I-.2125 I²) increases on [0,1]
 K=il*(q(.5)-q(.2125)*il)/t**2-(d*q(2.18)**2*ih*ih+q(2.72)*t**4*max(0,b)**3)
 z=a-2*(t-1);Z=b-2*(p-1)
 T=min(tl*z,tl*Z,th*z,th*Z)
 W=(32-B/p)*a-2*B*q(.041)/p
 E=q(.85)/4*(32-B/p)*jl**2+min(D0*K,D*K)+q(.17)*min(p**3*T,B*t**3*T)
 E+=q(.17)*min(p**4*max(0,a)**4*W,t**4*max(0,b)**4*W)-q(.019)*t*t*max(a*a,b*b)-q(1.03)*B*ih*sqrtup(D)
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
for a,b in [(-.94,0),(0,.5)]:
 n,d,A,J=run(q(a),q(b),q(.32),q(.82))
 print(a,b,n,d,float(A),float(J))

# V188 exact exceptional support sign. stdlib Python 3.
from fractions import Fraction as R
from math import isqrt
def q(a):return R(str(a))
def sqroot(a):return R(1+isqrt(int(a*10**24)),10**12)
def check(a,b,p,t,U,V):
 # L in [a,b], support [p,t], B in [1,B].
 B=q(1.05);s=q(.88);d=q(.082);c=0 if U==1 else q(.85)
 D=q(1.041)+b-p*p
 if D<0: return (1,1)
 D0=max(0,1+a-t*t)
 rl=1+a/4;rh=1+B*b/4
 hl=1/t**2-t/rl**3; hh=1/p**2-p/rh**3
 z=max(0,p/rh**2-1/p,1/t-t/rl**2)/2
 th=s-rl**-2; TH=s-rh**-2
 tap=min(a-a**4,b-b**4)
 TAP=min(b-a**4,q(.473))
 K=(1-V)*s
 A=q(1.15)+(1-U)*2*th*p*p-c*4*TH**2*t**4-d*K**2*t**6*q(2.2)**2
 P=t*t*(q(2.06)*U*TH+q(1.225)*B*s*V)
 def lo(x): return min(x,B*x)
 def hi(x): return max(x,B*x)
 m0=q(.15)+U+4*c*th*p*p/B+2*d*K*p**4
 m1=B*(q(.15)+U)+4*c*TH*t*t+2*d*K*t**4
 corr0=min(hl*m0,hl*m1);corr1=max(hh*m0,hh*m1)
 cl=lo(p/rh**3-K*t**3+(1-U)*th)+q(.68)*p**3*tap+corr0
 ch=hi(t/rl**3-K*p**3+(1-U)*TH)+q(.68)*t**3*TAP+corr1
 h=max(abs(hl),abs(hh))
 eD=min(hl,hl*B*B)*U/(2*(t*t if hl>=0 else p*p))-h*h*(c+d*t*t*q(2.18)**2+q(.85)*B*B/4)-q(.17)*16*t*t*b**3
 mix=a-2*(t-1)
 E=q(.85)*(32-B/p)*z*z+min(D*eD,D0*eD)+q(.17)*min(p*tap*mix,B*t*TAP*mix)
 E+=q(.17)*p*p*a**4*((32-B/p)*a-2*B*q(.041)/p)-q(.019)*b*b-q(1.03)*B*U*h*sqroot(D)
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
for a,b,u,v in [(.32,.82,1,0),(.82,1.17,.5,0),(1.17,1.285,.5,.2),(1.285,1.43,.5,.5)]:
 n,d,A,J=run(q(.5),q(1),q(a),q(b),q(u),q(v))
 print(a,b,n,d,float(A),float(J))


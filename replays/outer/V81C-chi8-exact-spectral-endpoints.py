from fractions import Fraction as F
from math import isqrt, comb
def atan(q):return sum(F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(150))
# atan truncated below; pi with safe rational enclosure.
pi=16*atan(5)-4*atan(239)
pnum=(pi-F(2,10**205))*10**320/2
small=isqrt(pnum.numerator//pnum.denominator)
assert F((small+2)**2,10**320)>(pi+F(2,10**205))/2
lo,hi=F(small,10**160),F(small+2,10**160)
rows=[(18,345,2.152),(19,335,2.125),(19,345,2.156),(19,355,2.188),(20,335,2.128),(20,340,2.144),(20,345,2.160)]
for n,j,C in rows:
 d=n-1;r=F((j*10000+isqrt(4*d*10**14+(j*10000)**2))//2+1,10**7);b=F(j,1000)
 assert r>0 and (r-F(1,10**7))*(r-b-F(1,10**7))<d<=r*(r-b)
 z=r*r/2;a=[F(1)]
 for i in range(1,361):a.append(a[-1]*z/i)
 P,Q=sum(a[:-1]),sum((-1)**i*c/(2*i+1) for i,c in enumerate(a[:-1]))
 # outward rounding J_0 only, to avoid very long rational denominators
 D=10**130
 J=[F((D*P*(lo-r*(Q+a[-1]/721)))//1,D)]
 K=[F((D*(P+2*a[-1])*(hi-r*Q))//1+1,D)]
 J.append(1-r*K[0]);K.append(1-r*J[0])
 for i in range(d-1):
  J.append((i+1)*J[i]-r*K[i+1]);K.append((i+1)*K[i]-r*J[i+1])
 I=sum(comb(d,i)*J[i]/r**i for i in range(d+1))
 Q=sum(comb(d-6,i)*J[i+k+2]*a/r**(i+k) for i in range(d-5) for k,a in enumerate((135,630,1125,920,297)))/270
 assert Q>F('.130') and 0<1/F('1.2804034')-I
 U=3-d/r**2+(1/F('1.2804034')-I)/Q
 assert U<F(str(C))-F('.00008')
 print(n,j,float(r),float(U),float(Q))
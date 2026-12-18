from fractions import Fraction as F
from math import comb,lcm,isqrt
def den(p):
 d=lcm(*(x.denominator for x in p))
 return [int(v*d) for v in p],d
def mul(p,r):
 c=[0]*(len(p)+len(r)-1)
 for i,a in enumerate(p):
  for j,b in enumerate(r):c[i+j]+=a*b
 return c
def fracpow(t,m,Y,K):
 # (1+t y)^m, y=Y u, 0<=u<=1; upper by odd Taylor
 assert K%2==1 and t*Y>=-1 and m>0
 n=int(m);j=m-n
 w=t*Y
 p,d=den([comb(n,i)*w**i for i in range(n+1)])
 if j==0:return p,d
 u0=F(1,2) if Y>0 else 0
 R=1+w*u0
 # upper endpoint R^j
 lo=10**16;hi=8*lo
 while hi-lo>1:
  a=(lo+hi)//2
  if F(a,10**16)**j.denominator>=R**j.numerator:hi=a
  else:lo=a
 a=F(1);v=[a]
 for k in range(1,K+1):
  a*=F(j-k+1,k)*w/R
  v.append(a)
 q,e=den([sum(v[i]*comb(i,h)*(-u0)**(i-h) for i in range(h,K+1))*hi/10**16 for h in range(K+1)])
 return mul(p,q),d*e
def expoly(a,b,K):
 # Taylor through K, upper for even K and lower for odd K on negative argument
 (a,b),D=den([a,b]); d=1;p=[1]
 if a>=0 and K%2==0:
  assert b<0 and a<10*D and K>=20
  p=[2]
 for i in range(K,0,-1):
  p=mul(p,[0,a,b]); d*=D*i;p[0]+=d
 return p,d
def integral(p,r,m,n,Y,b,s,k1=63,k2=15,K=192):
 P,d=fracpow(p,m,Y,k1);Q,e=fracpow(r,n,Y,k2)
 H,u=expoly(-(m*p+n*r+b/s)*Y,-(Y/s)**2/2,K)
 V=mul(mul(P,Q),H);L=lcm(*range(1,len(V)+1))
 return abs(Y)*F(sum((L//(i+1))*a for i,a in enumerate(V)),d*e*u*L)/s
s=F(13,8)
b0=F(".25910");b1=F(".26195")
p=F(".7397199");r=F(".117566");m=F(337,300);n=29-m
Y0=F(".700881")*integral(p,r,m,n,F(7),b0,s)+F(".440355")*integral(p,r,m,n,-1/p,b0,s)
print("Y0",float(Y0))
assert Y0 < F(".6994938")
b=F(".2619");T=F(".765607153236");h=F(".123804757719")
# inward argument nonnegative Taylor lower (odd), outward negative lower
Y=F(".700879")*integral(T,h,1,27,F(7),b,s,K=191)+F(".440353")*integral(T,h,1,27,-1/T,b,s,K=191)
print("Y",float(Y))
assert Y > F(".6964477")
import sympy as S
z=S.symbols("z")
Q=S.Rational
s=Q(13,8); x=Q(1,2);q=s*s
bl=Q(".25910");bh=Q(".26195");cl=Q("4.1083356");ch=Q("4.16637")
B0=bl*z/ch;B1=bh*z/cl
p0=s*z+B0;p1=s*z+B1
beta=(z-Q(".25"))/Q(".71")
r=beta**2*(1+(Q(".18")+Q(".4")*beta+Q(".30")*beta**4)*(1-beta))
fL=Q(".27")+Q(".22")*s+Q(".35")*(s-Q("1.015"))+Q(".08")*(s-Q("1.18"))
fH=Q(".39")+Q(".67")*s+Q(".065")*(s-Q("1.18"))
f=r*fL+(1-r)*fH
def ht(h):return r*h+(1-r)*(Q("1.28")-Q(".35")*s*(1-s/8))
def Ps(P,D):
 return r*(P+D)+(1-r)*(Q(".67")**2*q+(Q(".735")**2-Q(".67")**2)*s*(s-Q("1.18"))+Q(".35")**2*q*(1-s/8))-Q(".2")*r*(1-r)*(1-Q(".4")*r**5)*s
h=ht(Q(".633568"))
P=Ps(Q(".719166"),-Q(".075688")-Q(".21")*bl*(bl-z/cl))
U=Q(".027")*Q(".37")
def score(zL,zU):
 out=4*(1-Q(".699494"))-(q-1+bh*s*x)*P-h*h*(q-1+bh*s**3*Q(".7205"))+(q-1)*(f*f-Q(".49")**2+Q(".1078")*B0)+2*B0*Q(".4829")*(f-Q(".49"))+Q(".1062")*B0**2+2*(f-Q(".515")*p1)**2-bh*s**3*(Q("2.4")*(Q(".96")-z)*(x*z-z/ch)+Q("1.225")*Q(".04085"))+U*(p0*(q-1)+B0)+Q(".04675")*s**4*Q(".0999")-Q(".003")*(1+s)*(s-Q(".936"))**2-Q(".0131")
 L=S.Poly(out,z);n=L.degree()
 C=list(reversed(L.all_coeffs()))
 E=[sum(C[j]*comb(j,i)*zL**(j-i)*(zU-zL)**i for j in range(i,n+1)) for i in range(n+1)]
 B=[sum(E[i]*comb(k,i)/comb(n,i) for i in range(k+1)) for k in range(n+1)]
 print("score",n,float(B[0]),float(min(B)),all(B[i]>B[i+1] for i in range(n)))
 assert min(B)>Q(".0003")
score(Q(".77"),Q(".8625"))
def negative():
 b=Q(".2619");a=Q(".215");B=b*a;m=Q(".511")
 T0=Q(".765607153235");T1=Q(".765607153236")
 h0=Q(".123804757718");h1=Q(".123804757720")
 def X(t):return (1-t*t)**3-27*(x-t**3)**2
 assert X(T0)<0<X(T1)
 assert 27*h0*h0<1-T1*T1 and 27*h1*h1>1-T0*T0
 # separately the sharper top pair used in Y
 tu=Q(".76560715323580");hu=Q(".123804757719")
 assert X(tu)<0 and 27*hu*hu>1-tu*tu
 z0=a*(T0+27*h0);z1=a*(T1+27*h1)
 fs0=Q(".4837163");fs1=Q(".4837164")
 assert (fs0-Q(".27"))**2<Q(".22")**2*(1-B)<(fs1-Q(".27"))**2
 D=-Q(".083478")+Q(".21")*b*(a-b/2)
 H=ht(Q(".633567")).subs(z,z1)
 P=Ps(Q(".719165"),D).subs(z,z1)
 f0=f.subs(z,z1);f1=f.subs(z,z0)
 assert H>0 and f0>m*(s*z1+B)>fs1 and z1<Q(".96")
 Pi=T0**3/(1-b*s*T0)+27*h0**3/(1-b*s*h0)
 J=T0*(T0-x)*T0**2*(Q(".111")+Q(".30")*T0)
 G=s**4*(T1**4+27*h1**4-x*x)
 pp=s*z1+B
 result=4*(1-Q(".6964477"))-(q-1+b*s*x)*P-H*H*(q-1+b*s**3*Pi)+(q-1)*(f1*f1-fs0**2)+2*B*fs1*(f1-fs0)+2*(f1-m*(s*z0+B))**2+B*(m-fs0)**2+2*(Q(".49")**2-fs0**2)*(pp-1)**2-b*s**3*(Q("2.4")*(Q(".96")-z1)*(x*z0-a)+Q("1.225")*J)+U*(pp*(q-1)+B)+Q(".04675")*G-Q(".003")*(1+s)*(s-Q(".937"))**2
 print("adverse",float(result))
 assert result<-Q(".0004")
negative()
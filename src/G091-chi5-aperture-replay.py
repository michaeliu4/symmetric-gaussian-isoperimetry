# G87 elementary rational bracketing; not a sampling argument.
from fractions import Fraction as Q
from math import isqrt, factorial
D=10**16
N=145
z=Q('0.797884560802865355879892119868763736951717262')
def Fx(n,r):
 # r a fixed rational in [0,6]. Fixed Taylor remainder then sign interval arithmetic.
 assert 0<=r<=6
 x=r*r/2
 # Exact sum at x, separate first omitted term.
 a,b=x.numerator,x.denominator
 v=1;U=1
 for j in range(N,0,-1):
  U=j*b*v-a*U
  v=j*b*v
 F=Q(U,v)
 err=x**(N+1)/factorial(N+1)
 assert err<Q('1e-60')
 if n%2:
  # Integrated Taylor sum: nested recurrence, no transcendental calls.
  U=v=1
  for j in range(N,0,-1):
   U=(2*j+1)*j*b*v-a*(2*j-1)*U
   v=(2*j+1)*j*b*v
  p=z*F; c=z*r*Q(U,v)
 else:
  p=r*F; c=1-F
 for j in range(1 if n%2 else 2,n,2): p=p*r*r/j; c-=p/r
 # bound all 15 recurrence errors by (1+6)^2*36^15*1e-44 < 1e-18
 return p,c
eps=Q('1e-18')
def Cn(n,r):
 p,c=Fx(n,r)
 return (p+eps)/(1-c-eps)
def inv(n,m):
 # double only suggests upper and lower rational candidates
 from scipy.special import gammaincinv
 a=int((2*gammaincinv(n/2,float(m)))**.5*D)
 x,y=Q(a-200,D),Q(a+200,D)
 px,cx=Fx(n,x); py,cy=Fx(n,y)
 assert cx+eps<m<cy-eps and x*x>n-1
 return x,y,py-eps,px+eps
def Hb(n,m):
 x,y,l,h=inv(n,m);return l/(1-m)
def Ar(n,b):
 q=b*b+4*(n-1)
 x=(b+Q(isqrt(q.numerator*D*D//q.denominator),D))/2
 return Cn(n,x+Q(1,D))
af,ag,cf,cg=map(Q,['.58908949','.58908950','.60058488','.60058489'])
for m in (af,ag,cf,cg):
 x,y,l,h=inv(5,m);assert Q('2.24519')<x<y<Q('2.26645')
 assert Q('.53797552')<l<h<Q('.54352304')
 assert Q('.89575')<l/m<h/m<Q('.92265')
 assert Q('.46360776')<x-4/x<y-4/y<Q('.50157430')
 if m==af:assert l-inv(6,m)[3]>Q('1.17e-10')
 if m==ag:assert h-inv(6,m)[2]<-Q('2.54e-11')
 if m<cf:assert Q('2.47197')<inv(6,m)[0]<inv(6,m)[1]<Q('2.47198')
assert Hb(5,af)>Q('1.32272848') and Hb(5,cf)>Q('1.34690828')
floors=[44929,43824,42935,42200,41577,41041,40574,40160,39791,39459,39159,38884,38633,38401,38187,37988,37802,37628,37465,37312,37167,37031,36901]
ceilings=[59903,59698,59505,59322,59148,58984]
assert max(Ar(n,Q(p,10**5)) for n,p in enumerate(floors,6))<Q('1.32272811')
for n,m in enumerate(ceilings,23): assert Ar(n,Q(isqrt(4*D*D//(n+1))+1,D))+Q('.0000045')<Hb(5,Q(m,10**5))
assert Ar(29,Q(isqrt(4*D*D//30)+1,D))<Q('1.321003')
print('G87 signs, 23 floors, 6 cutoffs and rank-29 cap passed')

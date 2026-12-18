"""Rational endpoints for the five actual ties accessible at b<=.22."""
from fractions import Fraction as Q
from math import factorial,prod,isqrt
def at(x,n):return sum(((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n)),Q(0))
pi=(16*at(Q(1,5),32)-4*at(Q(1,239),33),16*at(Q(1,5),33)-4*at(Q(1,239),32))
S=10**35
def root(x):return Q(isqrt(x.numerator*S*S//x.denominator),S)
c=(root(2/pi[1]),root(2/pi[0])+Q(1,S))
def norm(k):
 return (c[0]/prod(range(1,k-1,2)),c[1]/prod(range(1,k-1,2))) if k%2 else (Q(1,2**(k//2-1)*factorial(k//2-1)),)*2
def CDF(k,R):
 a,b=norm(k); w=lambda j:R**(k+2*j)/(2**j*factorial(j)*(k+2*j))
 m=sum((-1)**j*w(j) for j in range(140));assert m>0
 return a*m,b*(m+w(140))
def dens(k,R):
 x,y=R;a,b=norm(k)
 e=lambda r,N:sum((-r*r/2)**j/factorial(j) for j in range(N))
 return a*x**(k-1)*e(y,140),b*y**(k-1)*e(x,141)
# Mass, radii brackets from independent directed Taylor signs.
R=[
[21,'0.541717 4.583757145488 4.583757145498 4.693284315189 4.693284315199','0.541718 4.583758932524 4.583758932534 4.693286102225 4.693286102235','.21880','.22053','.22052','.218162'],
[22,'0.540729 4.691519063042 4.691519063052 4.798510093720 4.798510093730','0.540730 4.691520849393 4.691520849403 4.798511880071 4.798511880081','.21375','.215361','.21535','.213152'],
[23,'0.539808 4.796865152151 4.796865152161 4.901488375047 4.901488375057','0.539809 4.796866937879 4.796866937889 4.901490160775 4.901490160785','.20903','.21055','.21053','.208471'],
[24,'0.538946 4.899949324079 4.899949324089 5.002355242890 5.002355242900','0.538948 4.899952894396 4.899952894406 5.002358813206 5.002358813216','.20461','.206031','.20602','.204085'],
[25,'0.538138 5.000913047424 5.000913047434 5.101236873587 5.101236873597','0.538139 5.000914832059 5.000914832069 5.101238658222 5.101238658232','.20046','.20180','.20178','.199966']]
for k,low,hi,*vals in R:
 p0,p1,bk0,xk1=map(Q,vals)
 gains=[]
 for j,s in enumerate([low,hi]):
  t,r0,r1,r2,r3=map(Q,s.split())
  for rank,a,b in [(k,r0,r1),(k+1,r2,r3)]:
   assert CDF(rank,a)[1]<t<CDF(rank,b)[0]
  A=dens(k,(r0,r1));B=dens(k+1,(r2,r3))
  g=A[0]-B[1] if j==0 else B[0]-A[1]
  assert g>0;gains.append(float(g))
  if j==0:
   assert p0<r2-k/r2 and bk0<r0-(k-1)/r0 and xk1>1/r0
  else: assert p1>r1-(k-1)/r1
 assert xk1/bk0<Q('.992')
 print(k,*vals,*gains)
p=Q('.22');c=Q('.782');C=(1-p*c)/(1+c);C1=C*(1+Q('.168')*Q('1.008')**2*Q('.9516')**2)
for f,Cj in [(Q('1.736'),C),(Q('1.580'),C1)]:assert Q('.96')/(Q('.20')+Q('.76')*Cj)<f
assert Q('2.09')*(1+Q('.22')/Q('.597'))/(1-Q('.22')/(4*Q('.9516')*Q('1.75')))<Q('2.958')

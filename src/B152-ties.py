"""Exact chi pressure endpoints used in B152. Small scalar intervals only."""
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
R=[
[17,'0.546534 4.124717062921 4.124717062931 4.246554203675 4.246554203685','0.546537 4.124722434762 4.124722434772 4.246559575516 4.246559575526','.24330','.24568','.9677'],
[18,'0.545175 4.244121476795 4.244121476805 4.362496464686 4.362496464696','0.545178 4.244126845488 4.244126845498 4.362501833379 4.362501833389','.23641','.23860','.9694'],
[19,'0.543929 4.360267252872 4.360267252882 4.475459246574 4.475459246584','0.543932 4.360272618762 4.360272618772 4.475464612465 4.475464612475','.23008','.23210','.971'],
[20,'0.542780 4.473404594819 4.473404594829 4.585657164705 4.585657164715','0.542783 4.473409958196 4.473409958206 4.585662528081 4.585662528091','.22423','.22610','.9724'],
[21,'0.541716 4.583755358453 4.583755358463 4.693282528154 4.693282528164','0.541719 4.583760719561 4.583760719571 4.693287889262 4.693287889272','.22','.22054','.9834']]
for k,low,hi,*vals in R:
 p0,p1,ratio=map(Q,vals);gains=[]
 for j,s in enumerate([low,hi]):
  t,r0,r1,r2,r3=map(Q,s.split())
  for rank,a,b in [(k,r0,r1),(k+1,r2,r3)]:
   assert CDF(rank,a)[1]<t<CDF(rank,b)[0]
  A=dens(k,(r0,r1));B=dens(k,(r2,r3))
  # The second density uses rank k+1.
  B=dens(k+1,(r2,r3))
  g=A[0]-B[1] if j==0 else B[0]-A[1]
  assert g>0;gains.append(float(g))
  if j==0 and k<21:assert p0<r2-k/r2
  if j==1:
   assert p1>r1-(k-1)/r1
   u=r3-k/r3
   if k==21:
    assert u<Q('.22')
    assert (1/r3+(Q(3)-p1)*(Q('.22')-u))/Q('.22')>ratio
   else:assert 1/(r3*r3-k)>ratio
 print(k,*vals,*gains)

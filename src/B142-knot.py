"""Exact two-mass bracket for the k=25 adjacent rank tie."""
from fractions import Fraction as Q
from math import factorial, prod, isqrt
# Interval enclosing pi; standard Machin identity alternating bounds suffice.
def atan_sum(x,n):return sum(((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n)),Q(0))
pi=(16*atan_sum(Q(1,5),32)-4*atan_sum(Q(1,239),33),
    16*atan_sum(Q(1,5),33)-4*atan_sum(Q(1,239),32))
scale=10**35
def floor_sqrt(r): return Q(isqrt((r.numerator*scale**2)//r.denominator),scale)
c=(floor_sqrt(2/pi[1]),floor_sqrt(2/pi[0])+Q(1,scale))
def coeff(k):
 return (c[0]/prod(range(1,k-1,2)),c[1]/prod(range(1,k-1,2))) if k%2 else (Q(1,2**(k//2-1)*factorial(k//2-1)),)*2
def poly(k,r,i):return r**(k+2*i)/(2**i*factorial(i)*(k+2*i))
def cdf(k,r):
 a,b=coeff(k);s=sum((-1)**i*poly(k,r,i) for i in range(140));assert s>0
 return a*s,b*(s+poly(k,r,140))
def density(k,rs):
 u,v=rs; a,b=coeff(k)
 def e(r,N):return sum((-r*r/2)**i/factorial(i) for i in range(N))
 return a*u**(k-1)*e(v,140),b*v**(k-1)*e(u,141)
rows=[('.538138',('5.000913047424','5.000913047433'),('5.101236873587','5.101236873596'),1),
      ('.538140',('5.000916616694','5.000916616704'),('5.101240442857','5.101240442867'),-1)]
for t,aa,bb,sign in rows:
 R25,R26=[tuple(map(Q,zz)) for zz in (aa,bb)]
 for k,(lo,hi) in [(25,R25),(26,R26)]:
  assert cdf(k,lo)[1]<Q(t)<cdf(k,hi)[0]
 A,B=density(25,R25),density(26,R26)
 g=A[0]-B[1] if sign==1 else B[0]-A[1]
 assert g>0
 print(t,sign,float(g))
assert Q(rows[0][2][0])-25/Q(rows[0][2][0])>Q('.20046')
assert Q(rows[1][1][1])-24/Q(rows[1][1][1])<Q('.20180')
assert 1/(Q(rows[1][2][1])**2-25)>Q('.9778')
print('knot pressure and lower reciprocal ratio passed')

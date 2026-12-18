"""Exact checks for S98f's finite-curvature-list width bound."""
from fractions import Fraction as F
from math import isqrt,factorial
q=lambda s:F(str(s))
B=q('.06454');v=q('.9255');D=77;a=(1+v)/2
pi0=q('3.1415926');pi1=q('3.1415927')
def lo(x):
 k=10**13
 return F(isqrt((x*k*k).numerator//(x*k*k).denominator),k)
def up(x):return lo(x)+F(1,10**13)
sqrtpi0,sqrtpi1=lo(pi0),up(pi1)
a0,a1=lo(a),up(a)
v0,v1=lo(v/D),up(v/D)
l0=v*v0/3;k1=F(3,4)*v1
def L(x):return 1-x+x*x/2-x**3/6
assert 3*sqrtpi1/(4*a0)<q('1.36')
assert 16/(5*sqrtpi0*a0)<q('1.90')
base=sqrtpi0/(2*a1)-B/(2*a)+B*B*sqrtpi0/(8*a*a1)-B**3/(12*a*a)
first=l0/(2*a*a)*L(q('1.36')*B)/(1+q('1.36')*k1)
second=15*sqrtpi0*l0*l0/(32*a**3*a1)*L(q('1.90')*B)/(1+q('1.90')*k1)**2
assert base>q('.87064') and first>q('.01503') and second>q('.000718')
assert base+first+second>sqrtpi1/2
def expup(x,n):
 return sum(x**k/factorial(k) for k in range(n+1))+x**(n+1)/factorial(n+1)/(1-x/(n+2))
assert expup(B+a,20)<1/q('.35') and v1<q('.11')
assert q('.4')*q('.35')*q('.36')/q('2.22')>q('.022')
assert 2*B*B<q('.022')/q('1.26')
y=(77+B*B/(1+v))/128
ratio=pi0*F(77**77,2**76*factorial(38)**2)/expup(y,14)**128
assert ratio>q('1.000001')
print('three exterior lower terms:',*[float(x) for x in (base,first,second)])
print('total exterior lower:',float(base+first+second))
print('rank-78 squared modal-width ratio >',float(ratio))

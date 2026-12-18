"""Independent bounded API validation; Python Fraction list oracle, no SymPy arithmetic."""
from fractions import Fraction as F
from flint_ring import ring,QQ,Polynomial
from math import lcm
R,x=ring('x',QQ)
def trim(a):
 a=list(map(F,a))
 while len(a)>1 and a[-1]==0:a.pop()
 return a or [F(0)]
def add(a,b):return trim([(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))])
def neg(a):return [-z for z in a]
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,v in enumerate(a):
  for j,w in enumerate(b):c[i+j]+=v*w
 return trim(c)
def power(a,n):
 p=[F(1)]
 for _ in range(n):p=mul(p,a)
 return p
def derivative(a):return trim([i*a[i] for i in range(1,len(a))])
count=0;coeffs=0
def check(p,a):
 global count,coeffs
 a=trim(a);d,num=p.clear_denoms();assert d>0
 assert d==lcm(*(v.denominator for v in a)),(d,a)
 for j in range(len(a)+5):assert F(num.get((j,),0),d)==(a[j] if j<len(a) else 0),(j,a)
 if any(a):assert p.degree()==len(a)-1
 else:assert p.degree()<=0
 count+=1;coeffs+=len(a)+5
for degree in [0,1,6,13,32]:
 a=[F((-1)**i*(i*i+3),[3,7,11,13][i%4]) if i%5 else F(0) for i in range(degree+1)]
 p=sum((QQ(v.numerator,v.denominator)*x**i for i,v in enumerate(a)),R.zero)
 b=[F(2,17),F(-7,19),F(0),F(11,23)];q=sum(QQ(v.numerator,v.denominator)*x**i for i,v in enumerate(b))
 for pp,aa in [(p,a),(p+q,add(a,b)),(p-q,add(a,neg(b))),(-p,neg(a)),(p*q,mul(a,b)),(p/QQ(-7,11),[v/F(-7,11) for v in a]),(p**0,[1]),(p**2,power(a,2)),(p.diff(x),derivative(a)),(3-p,add([3],neg(a))),(3+p,add([3],a)),(3*p,[3*v for v in a]),(p-p,[0])]:check(pp,aa)
 check(p,a);check(x,[0,1]);check(R.zero,[0])
# Exact decimal/exponent/Fraction/fmpq coercion and immutable sharing.
for v in ['0','-0.125','1e-60','-314159265358979323846/100000000000000000000',F(-2,9),QQ(7,31)]:
 z=QQ(v);assert F(str(z))==F(str(v));check(Polynomial(z),[F(str(v))])
R0=F('2.266449363199976077080786644676');h=F('1.875')
a=[R0,h-R0];p=QQ(R0)+QQ(h-R0)*x
# Representative reversed knot chart, its double zero, derivative scaling and degree84.
check((p-QQ(R0))**2,[0,0,(h-R0)**2])
check((p+2)**14,power(add(a,[2]),14))
check(((p+2)**14).diff(x)/QQ(h-R0),[v/F(h-R0) for v in derivative(power(add(a,[2]),14))])
check((p-QQ(R0))**84,power(add(a,[-R0]),84))
try:p/QQ(0)
except ZeroDivisionError:pass
else:raise AssertionError('zero division not rejected')
print('PASS Python Fraction oracle:',count,'polynomial comparisons;',coeffs,'exact coefficients, including zero/reflected/mixed/reversed-knot/degree84 cases')

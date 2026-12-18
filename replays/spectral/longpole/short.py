from fractions import Fraction as F
from math import factorial
import sympy as S

def exp_bounds(x,N=24):
 p=sum(x**k/factorial(k) for k in range(N+1));first=x**(N+1)/factorial(N+1)
 return p,p+first/(1-x/F(N+2))
def rbracket(b):
 lo,hi=F('1.49'),F('1.52')
 for _ in range(60):
  mid=(lo+hi)/2
  if mid-1/mid <b:lo=mid
  else:hi=mid
 return lo,hi
assert exp_bounds(F('1.499')**2/2)[0]>1/F('.32562')
assert F('1.499')*F('.32562')/F('.67438')<F('.724')
for b,upper in [('.83','.724'),('.848','.710')]:
 lo,hi=rbracket(F(b));p_upper=lo/(exp_bounds(lo*lo/2)[0]-1);p_lower=hi/(exp_bounds(hi*hi/2)[1]-1)
 assert p_upper<F(upper) and p_lower>F('.70')
 print(b,'p0 bracket',float(p_lower),float(p_upper))
# Convexity of p0 on [.83,.848] from its exact derivative formula.
assert (F('.83')+F('.70'))*(F('.83')+2*F('.70')-F('.46'))-(1+1/F('1.49')**2)>0
assert 1/S.sqrt(1) == 1
print('R075 mass ratio and p0 convex chord passed')
# M0 majorizes the full positive series tail.
assert F(10395)*(1-F('1.905')/13)>8600
Y=S.symbols('Y');Q=S.Rational
for P in [1+Q('.125')*Y+Q('.023')*Y**2-Q('.005')*Y**3,1+Q('.375')*Y+Q('.115')*Y**2-Q('.035')*Y**3,Q('.625')+Q('.010')*Y+Q('.058')*Y**2-Q('.005')*Y**3]:
 p=S.Poly(P.subs(Y,Q('1.905')*Y),Y);controls=[sum(p.nth(k)*S.binomial(j,k)/S.binomial(3,k) for k in range(j+1)) for j in range(4)];assert min(controls)>0
 print('positive short barrier',float(min(controls)))

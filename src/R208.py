from math import comb
from fractions import Fraction as F
import sympy as sy
q=sy.Symbol("q");f=sy.Rational
def B(p,l,h):
 a=sy.Poly(p,q); n=a.degree()
 if not a:return 0
 # Bernsteins from shifted power series
 t=a.compose(sy.Poly(l+(h-l)*q,q)).all_coeffs()[::-1]
 return min(sum(t[j]*f(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1))
t=q; p=1-t*t
nu=f('1.225');mu=f('.04675');s=f('6.8')*(1-f('.5')*t**2)
for l,h in [(0,f('.18')),(f('.18'),f('.718'))]:
 c=f('.33')*f('.73')**2/f('.55')**3
 g=0 if l==0 else c*(t-f('.18'))**3
 gp=0 if l==0 else g.diff(t)
 for x in [f('.38'),f('.448')]:
  E=2*mu*t
  F=(t**3 if g!=0 else 1)
  Z=F*s
  I=4*mu*t*F+(0 if l==0 else 2*nu*g*(t+s/46))
  for case in [0,1]:
   Q=case*(f('.119')-t*g)
   H=f('.2357')-f('.006')-nu*(Q+t*g)
   k1=(H+mu*t*t)*Z
   k2=(3*H-mu*t*t)*Z+(0 if l==0 else 2*nu*g*t**2*s)
   a=sy.expand(k1*t*t+k2*p-H*Z-mu*(1-2*t*t+2*t*x)*Z+4*nu*Q*Z/3-f('.221')*Z+I*p**2)
   b=sy.expand(k1*p+k2*t*t+(nu*gp*Z+I*t*t)*p)
   d=sy.expand(t*(k2-k1+I*p)*p+E*t*(t-x)*Z/2)

   det=a*b*p-d*d
   m=B(det,l,h); assert m>f(".00001046")
   print(float(l),float(x),case,float(m),float(det.subs(q,h)))

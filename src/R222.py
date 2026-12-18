from sympy import *
from math import comb
x,s,w=symbols('x s w')
f=lambda n:Rational(str(n))
def test(C0=.512,A=.31,J=-.3,C=.43,D=3.15,m=.975,Z=.96,verbose=False):
 C0,A,J,C,D,m,Z=map(f,[C0,A,J,C,D,m,Z])
 z=f(.20)+(Z-f(.20))*x
 R=x**2*(1+(f(.18)+f(.4)*x+f(.30)*x**4)*(1-x))
 p=C0+A*(s*s-1)+J*w+C*w*w+D*(s-m*(1+w))**2
 L=f(.27)+f(.22)*s
 for l in (L+f(.075)*(1-s/f(.7)),L,L+f(.35)*(s-f(1.015)),L+f(.35)*(s-f(1.015))+f(.08)*(s-f(1.18))):
  G=(p.subs(w,s*z-f(.975))-R*l-(1-R)*(f(.345)+f(.735)*s))
  a,b,c=Poly(G,s).all_coeffs()
  vv=Poly(4*a*c-b*b,x)
  def check(l,r,d=0):
   vv0=Poly(vv.as_expr().subs(x,l+(r-l)*x),x)
   n=vv0.degree()
   V=min(sum(vv0.nth(j)*comb(k,j)/comb(n,j) for j in range(k+1)) for k in range(n+1))
   if V>0 or d>=7:return d,float(V)
   y=(l+r)/2
   k1,x1=check(l,y,d+1);k2,x2=check(y,r,d+1)
   return max(k1,k2),min(x1,x2)
  a0,b0,c0=Poly(p-l,w).all_coeffs()
  q,r,t=Poly(4*a0*c0-b0*b0,s).all_coeffs()
  print(check(f(0),f(1)),float(t-r*r/(4*q)),float(q))
test(.49586,.231,-.183,1.537,6.965,.985)

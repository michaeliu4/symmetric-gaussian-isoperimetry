from sympy import Rational as R,Poly,Symbol
from math import comb
x=Symbol("x")
def f(v):return R(str(v))
def ctrl(l,r,k,g):
 h=(1-f(.487)*k*k)*(f(.24)+2*(x-R(1,2))**2)-f(.22)*(1-g*(1-x))**2
 p=Poly(h.subs(x,f(l)+x*(f(r)-f(l))),x)
 n=p.degree()
 m=min(sum(p.nth(j)*R(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1))
 print(l,r,g,float(m))
 assert m>0
for g in (2,f(2.1)):
 ctrl(.45,.66,f(1.36),g)
 ctrl(.66,1,f(2.22)-f(1.3)*x,g)
 ctrl(1,1.71,f(2.22)-f(1.3)*x,g)

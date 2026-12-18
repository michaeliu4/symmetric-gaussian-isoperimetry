
from math import comb
import sympy as S
from sympy import Rational as Q
def f(x):return Q(str(x))
def p(v):
 return Q(str(v))
def check1(expr,y,l,r,N=None):
 z=S.Poly(expr,y);n=(N or z.degree())
 h=z.compose(S.Poly(p(l)+(p(r)-p(l))*y,y)); c=[sum(h.nth(k)*Q(comb(i,k),comb(n,k)) for k in range(i+1)) for i in range(n+1)]
 print(z.degree(),n,float(min(c)))
 assert min(c)>0

y=S.Symbol("y")
check1(p(.139)*(y*y+p(.3176)*y+1)*(y+p(.545))**2-y*(y-p(.795))**2,y,.139,2.68,80)
def cmp(m,o,b,l,Ymax,jj,ss,lo,hi):
 y,v=S.symbols('y v')
 if m==2:m=(18 if b>.33 else 19)*p(b)**2*y*y
 else:m=p(m)
 b=p(b);l=p(l);Y=p(Ymax)-y; B=b*b*y; L=p(2.36)*Y*v
 g=p(.508)-b*b*(y+L)/4
 T=p(.567)*(m-1+B)+p(.33)*L
 T=T+p(.75)*(1-v)**3*(p(.377)*(m-1+B)+p(1.217)*L-T)
 C=1-b*(b*y+p(.36)+p(1.59)*T)
 s=p(ss)
 Y0=p(.9765 if b>p(.33) else .9788)
 d0=(18 if b>p(.33) else 19)
 W=(1+b/p(o))*(Y0-y-p(.8)*(1-m/(d0*b*b*y*y)))-l/p(o)*L
 u0=(1-B)**2*(1+p(.125)*l)**2*C*s
 u1=(s+1)*b*b*(T-L*C)
 w=p(.63 if b>p(.33) else .61)-p(1.9)*(y-p(.8))
 eps=(1+b*y)*(y-g)*w*w
 e=(1+b*g)*(1-w)**2
 V=g+2*w*(y-g)+w*w*(g-(2+l*y)*y)
 h=1+l*g
 j=V*h*h+e*(y-g)*(2*h+b*(y-g))
 d=(((m*g-(g+eps)*(1-m/(d0*y))-V*b*b*L-e*W)*h*h)*u0-j*u1)
 Z=S.Poly(S.cancel(y*y*d),y,v)
 print(float(o),m,Z.degree_list(),end=" ")
 lo=p(lo);hi=p(hi)
 m1,m2=Z.degree_list()
 W0=S.Poly(Z.as_expr().subs(y,lo+(hi-lo)*y).expand(),y,v)
 for N in (100,):
  P0=[[sum(W0.nth(k,j)*Q(comb(i,k),comb(N,k)) for k in range(min(m1,i)+1)) for j in range(m2+1)] for i in range(N+1)]
  lower=min(sum(P0[i][j]*Q(comb(h,j),comb(60,j)) for j in range(min(h,m2)+1)) for i in range(N+1) for h in range(61))
  print(N,float(lower),end=' ')
  if lower>0:break
 print()
 assert lower>0


for b,l,Y,ms,hi in [(.341,.3349,.9763,[1.485,2],.901),(.3229,.3176,.9785,[1.43,2],.948)]:
 for o in [.586,.756]:
  for z in ms:
   cmp(z,o,b,l,Y,.38,.58,.842 if b>.33 else .849,hi)
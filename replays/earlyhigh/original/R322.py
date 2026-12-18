
from sympy import Rational as Q,Symbol,Poly,cancel
from math import comb
def p(x):return Q(str(x))
def check(b,l,Y,mlo,ylo,g,w):
 b,l,Y,mlo,l0,g,w=map(p,(b,l,Y,mlo,ylo,g,w))
 r=Symbol('r');y=l0+(Y-l0)*r
 for m in (mlo,2*y):
  for v in (0,1):
   for o in [p(.586),p(.756)]:
    s=p(.66)
    B=b*b*y; L=p(2.16)*(Y-y)*v
    W=(1+b/o)*(Y-y)-l/o*L
    T=p(.4)*(p(2.25)*W+p(.72)*L)+p(.6)*(p(.377)*(m-1+B)+p(1.218)*L)
    C=1-b*(b*y+p(.36)+p(1.59)*T)
    u0=(1-B)**2*(1+p(.125)*l)**2*C*s
    u1=(s+1)*b*b*(T-L*C)
    eps=(1+b*y)*(y-g)*w*w
    e=(1+b*g)*(1-w)**2
    V=g+2*w*(y-g)+w*w*(g-(2+l*y)*y)
    h=1+l*g
    j=V*h*h+e*(y-g)*(2*h+b*(y-g))
    d=(((m*g-(g+eps)*(1-l*l*y)-V*b*b*L-e*W)*h*h)*u0-j*u1)
    z=Poly(d,r)
    B6=[sum(z.nth(k)*Q(comb(i,k),comb(6,k))for k in range(i+1))for i in range(7)]
    assert z.degree()<=6 and min(B6)>p(.00121)
    print(int(min(B6)*10**8))
check(.341,.3349,.9763,1.485,.866,.475,.48)
check(.3229,.3176,.9785,1.430,.872,.478,.48)
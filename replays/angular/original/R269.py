import sympy as S
from sympy import Rational as R,Poly
from math import comb,lcm
import numpy as np
b,x,t=S.symbols('b x t')
from functools import cache
@cache
def bintrans(n,l,r):
 l=R(l)
 if r==None:r1=R(1)
 else:r1=R(r)-l
 m=lcm(l.q,r1.q)
 h=lcm(*(comb(n,i) for i in range(n+1)))
 mat=np.empty((n+1,n+1),object)
 for j in range(n+1):
  for i in range(n+1):
   m0=int(l*m);m1=int(r1*m)
   mat[j,i]=sum(comb(i,k)*m0**(i-k)*m1**k*m**(n-i)*comb(j,k)*(h//comb(n,k)) for k in range(min(j,i)+1)) if r!=None else (comb(i,j)*m0**(i-j)*m**(n-i+j)*h if i>=j else 0)
 return mat,h*m**n
def bounds(poly,vars,degs,steps):
 p=Poly(poly,*vars).clear_denoms(convert=True)
 a=np.zeros(tuple(1+i for i in degs),dtype=object)
 for e,v in p[1].terms():a[e]=int(v)
 for i,(n,s) in enumerate(zip(degs,steps)):
  M,k=bintrans(n,*s); a=np.moveaxis(np.tensordot(M,a,axes=(1,i)),0,i)
  if not i:div=int(p[0])
  div*=int(k)
 
 
 return int(a.min())/div







from sympy.polys.rings import ring
U,u,w=ring('u,w',S.QQ)
r=1+u*u;t=2*u;h=1-u*u;p=h*h
def polys(c,l):
 D=3*c*r**2-l*t*t;L=(l+c)*r**2-2*l*t*t;N=t*(L+l*t*t);X=t**3+w*p*h
 f=t*(t-w*h);Y=h*r**2-X
 a=c*r**6-9*p*f**2
 b=-N*r**4+9*p*f*X
 d=-(N+l*t*t*h)*r**4-9*p*f*Y
 e=D*r**6-(1-w)*p*(L*r**4+9*X**2)
 j=-p*((L+l*t*h)*r**4-9*X*Y)
 g=(D+4*l*t*h)*r**6-w*p*((L+2*l*t*h)*r**4+9*Y**2)
 return [a,a*e-(1-w)*b*b,a*(e*g-w*(1-w)*j*j)-(1-w)*b*b*g-w*e*d*d+2*w*(1-w)*b*d*j]
def test(c,l,cuts):
 for A,deg in zip(polys(c,l),[6,14,22]):
  while not A%r: A=A//r;deg-=1
  z=A.as_expr()
  print(deg,A.degrees())
  print([bounds(z,[S.Symbol('u'),S.Symbol('w')],A.degrees(),[(i,j),(R(1,7),1)]) for i,j in zip(cuts,cuts[1:])])
for c,l,cut in [('1.46','2','.485'),('1.696','2.5','.456'),('1.965','3','.429'),('2.079','3.2','.42'),('2.543','4','.40'),('3.14','5','.38'),('5.562','9','.35'),('7.388','12','.35')]:
 print(c,l);test(R(c),R(l),[0,R(cut),1])
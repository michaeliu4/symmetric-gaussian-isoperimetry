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
 
 
 return R(int(a.min()),div)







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
  vals=[bounds(z,[S.Symbol('u'),S.Symbol('w')],A.degrees(),[(i,j),(0,1)]) for i,j in zip(cuts,cuts[1:])];assert min(vals)>0;print(list(map(float,vals)))
test(R("2.659"),R(4),[0,R(".394"),1])

def q(a):return R(str(a))
def bf(z,lo,hi):
 return bounds(z,[b,x],[7,8],[(q(.20),q(.22)),(q(lo),q(hi))])
p=q(.22);g=q(.489);a=q(.368);c=q(2.659)/(16*a)
def hh(y):return p*(1-q(.86)*p*y)**2/(16*a)
def cc(y):return q(.10766)+q(.02680)*y
for y in (q(.5),q(1)):
 B=p*p*y
 J=hh(y)+p*p*(y+8*a/q(1.725)-a)-c*B/2+(hh(y)+p*q(.314)+c*B)**2/(4*c*(1-B/2))
 assert cc(y)>J
print('l T d pre')
for lt,Tt in [(1.211,.339),(1.174,.335),(1.10,.326),(1.08,.324),(1,.316),(.9,.307)]:
 L,T=q(lt),q(Tt)
 den=1-c-L*cc(q(.665))
 m=T*den-a*(q(.33)+q(.665)*p*p)
 print(lt,Tt,float(den),float(m))
 assert den>0 and m>0
 mn=[1]*2
 for lo,hi in [(q(.665),q(.72)),(q(.72),q(.75)),(q(.75),q(.77)),(q(.77),q(.8)),(q(.8),q(.89)),(q(.89),q(1))]:
  y=x;w=q(1.33)-q(1.08)*y if lo<q(.8) else q(2.375)*(1-y)
  e=(1/g+b)*(1-w)**2;eps=(1+b*y)*(y/g-1)*w*w;D=1+2*w*(y/g-1)+w*w*(1-(2+b*y)*y/g)
  C1=(1+g*b)**2;J1=C1*D+e*(y-g)*(2+b*(g+y));K=C1-q(1.161)*b*b*J1
  for om in (q(.597),q(.76)):
   F=C1*(eps*(1-b*b*y)+e*(1+b/om)*(1-y-q(.118)*b*b))
   Q=C1*(D*b*b-b*e/om)+J1*b*b*(q(2.36)-q(1.161)*b*b)
   for l in (0,L):
    P=(1-c)*K-l*(a*Q+cc(y)*K)
    mn[0]=min(mn[0],bf(P,lo,hi));mn[1]=min(mn[1],bf(P*T-a*F,lo,hi))
 print(*map(float,mn));assert min(mn)>0
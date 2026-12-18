import sympy as S, numpy as np
from sympy import Rational as Q
from math import comb,lcm
from functools import cache
@cache
def mat(n,l,r,N):
 l=Q(l);r=Q(r);s=r-l
 m=lcm(int(l.q),int(s.q))
 a=int(l*m);b=int(s*m)
 f=lcm(*(comb(N,i) for i in range(n+1)))
 M=np.empty((N+1,n+1),object)
 for j in range(N+1):
  for i in range(n+1):
   M[j,i]=sum(comb(i,k)*a**(i-k)*b**k*m**(n-i)*comb(j,k)*(f//comb(N,k)) for k in range(min(j,i)+1))
 return M,f*m**n
def bern(P,args):
 denom,A=P.clear_denoms()
 V=np.zeros(tuple(k+1 for k in A.degrees()),dtype=object)
 for row,coeff in A.items():V[row]=int(coeff)
 for axis,(l,r,N) in enumerate(args):
  M,w=mat(A.degrees()[axis],l,r,max(A.degrees()[axis],N))
  V=np.moveaxis(np.tensordot(M,V,axes=(1,axis)),0,axis);denom*=w
 return Q(min(V.flat),int(denom))
from sympy.polys.rings import ring

K,h,z=ring("h z",S.QQ)
rho=Q("1.0145");a=Q(".518");w=1-a
H=Q(".288");C=Q(".041");om=Q("2.35");B=Q(".000288");al=Q(".065");P=Q(".03675")
d=47; sig=m=Q(1,2);lm=1+sig;b=Q(".38");j=Q(".028");s=sig+j*lm
F=rho**2*sig/16-lm*P+B*(lm*(d+(d+49)*j)+s*s/al)
W=rho**2/16+B*(d+(4*s-lm)/(4*al))-P-(lm-4*om*C)**2/(16*om)
disc=-4*F*W-B**2*(d+21)*(lm+b*b)**2/4
cap=m*H**2-om*(H**2-C)**2-P
assert min(W,-F,disc,cap)>0
print('W -F discriminant cap',[int(v*10**12) for v in [W,-F,disc,cap]])
def Z(k):
 return (1-k)*(1+(2*a-1)*k)/a**2
def Y(k):
 return (m*h**2-om*(h**2-C)**2-P)*h**2+B*(k*k+(1-al)*Z(k))
def upper(bb):
 k=(1+z)/2;u=1-w*k
 return Y(k)*u*u+h*h*((rho-k)*(k-bb*h)*u**2-Z(k)*(a*a*h*h+w*(k-bb*h)*u)**2)
def lower(k,ck):
 u=1-w*k
 return (d*Y(k)+h*h*ck)*(d-Z(k)*w**2*(d-1))*u**2-Z(k)*h*h*(d*a*a*h*h+w*k*u)**2
k=b*h+(1-b*h)*z
ps=[upper(0),upper(b),lower(b*h*z,0),lower(k,(k-b*h)**2)]

for i,p in enumerate(ps):
 hp=[0,150,288] if i<=1 else ([0,288] if i==2 else [0,96,192,288])
 hz=1 if i<3 else 2
 v=[int(bern(p,[(Q(lo,1000),Q(hi,1000),0),(Q(j,hz),Q(j+1,hz),0)])*10**12) for lo,hi in zip(hp,hp[1:]) for j in range(hz)]
 assert min(v)>0
 print(i,p.degrees(),v)


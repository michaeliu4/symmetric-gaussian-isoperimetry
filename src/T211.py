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
K,d,h,z=ring("d h z",S.QQ)
a=Q(".545");w=1-a;b=Q(".270");b0=Q(".25");rho=Q("1.020");r=rho/4
om=Q("2.18");D=13;B=Q(".00068");al=Q(".12");H=Q(".37");u=Q("1.16")
sig=Q(".790")-Q(".0072")*d
lm=1+sig;m=1-sig;A=Q(".03208")+Q(".00049")*d
bt=Q(".0");v=lm-bt;j=Q(".0278");s=sig+lm*j
F=r*r*sig-lm*A+B*(lm*(d+(d+25)*j)+s**2/al)
c2=B*B*(d+20)*(lm**2/4+b*b*v)
W=r*r-A+B*(d+(4*s-v)/(4*al))-(lm-4*om/D)**2/(16*om)
disc=-4*F*W-c2
# geometric alternatives
capL=d*(m*H**2-om*(H**2-Q(1,D))**2+B*u**2-A)+H**2*(u-b)**2
capH=m*H**2-om*(H**2-Q(1,D))**2+B*u**2-A+(rho-1)*(1-b*H)
big=(m*h**2-om*(h**2-Q(1,D))**2-A+(rho-1)*(1-b*h))*h**2+B
k=u*h+(1-u*h)*z
Z=(1-k)*(1+(2*a-1)*k)/a**2
den=1-w*k
Y=(m*h**2-om*(h**2-Q(1,D))**2-A)*h**2+B*(k*k+(1-al)*Z)
low=(d*Y+h**2*(k-b*h)**2)*(d-Z*w**2*(d-1))*den**2-Z*h**2*(d*a*a*h*h+w*(k-b0*h)*den)**2

# Every test is simultaneous for d in [15,35].
for name,p,nh,nz in [('W',W,1,1),('-F',-F,1,1),('disc',disc,1,1),('capL',capL,1,1),('capH',capH,1,1),('big',big,2,1),('low',low,5,2)]:
 g=min(bern(p,[(15,35,0),(Q(i,nh)*H,Q(i+1,nh)*H,0),(Q(j,nz),Q(j+1,nz),0)]) for i in range(nh) for j in range(nz))
 print(name, p.degrees(), int(g*10**9))
 assert g>0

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
K,d,H0,z=ring("d H0 z",S.QQ)

for D,sigma,b1,j1 in [(20,".650",".341",".03531"),(19,".660",".341",".03531"),(16,".678",".341",".03531"),(14,".684",".341",".03531")]:
 print("D,sigma,b1,j",D,sigma,b1,j1)
 d=K(D)
 x=d-30
 sig=Q(sigma);lm=1+sig;m=1-sig
 rho=Q("1.024")-Q(".0002")*d
 a=Q(".56")-Q(".00065")*d;w=1-a
 H=Q(".415")-Q(".0025")*d
 C=Q(".068")-Q(".0024")*x+Q(".00004")*x*x
 om=Q("1.45")+Q(".022")*d
 B=Q(".00048")-Q(".0000174")*x+Q(".00000035")*x*x
 al=Q(".154")-Q(".002")*d
 eps=Q(".00033")-Q(".000014")*x+Q(".0000004")*x*x
 b=Q(b1);b0=Q(".3176");j=Q(j1);s=sig+j*lm
 G=lm*al;P=(rho**2*sig/16+eps)*al+B*(G*(d+(d+25)*j)+s*s)
 W=(G*(rho**2/16+B*d)-P+B*lm*(4*s-lm)/4)*16*om-G*(lm-4*om*C)**2
 disc=4*eps*W-G*16*om*B**2*(d+22)*(lm**2/4+b*b*lm)
 cap=G*(m*H**2-om*(H**2-C)**2+B*(b0**2))-P
 for k0 in [Q(1,2),Q(1)]:
  for h0 in [0,H]:
   U=1-w*k0
   v= (k0-b*h0-(rho-1))*(a*U)**2-(1+(2*a-1)*k0)*(a*a*h0**2+w*(k0-b0*h0)*U)**2
   l=bern(v,[(15,47,0),(0,1,0),(0,1,0)])
   print("corner",k0,h0,v.degrees(),int(l*10**9))
   assert l>0
 h=H*H0
 big=(G*(m*h**2-om*(h**2-C)**2+(rho-1)*(1-b*h))-P)*h**2+G*B
 k=b0*h+(1-b0*h)*z
 Z=(1-k)*(1+(2*a-1)*k)
 den=1-w*k
 Y=a*a*(G*(m*h**2-om*(h**2-C)**2)-P)*h**2+G*B*(k*k*a*a+(1-al)*Z)
 Ck=(k-b*h)**2-(b-b0)**2*h*h
 low=(d*Y+G*a*a*h**2*Ck)*(d*a*a-Z*w**2*(d-1))*den**2-Z*a*a*G*h**2*(d*a*a*h*h+w*(k-b0*h)*den)**2
 def test(p,nh,nz,nd=1,ns=(0,0,0)):
  return min(bern(p,[(Q(15)+Q(32*b,nd),Q(15)+Q(32*b+32,nd),ns[0]),(Q(i,nh),Q(i+1,nh),ns[1]),(Q(j,nz),Q(j+1,nz),ns[2])]) for i in range(nh) for j in range(nz) for b in range(nd))
 for name,p,nh,nz in [('W',W,1,1),('disc',disc,1,1),('cap',cap,1,1),('big',big,2,1),('low',low,15,6)]:
  g=test(p,nh,nz)
  print(name,p.degrees(),int(g*10**9))
  assert g>0
 

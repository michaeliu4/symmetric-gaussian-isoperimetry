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
 return a.min()/div



e=R('.49');c=R('.22');j=R('.57');a=R('.905');l=R('1.0015')
for X,cost,rec in [('.46','.0267','1.054'),('.50','.0293','1.059')]:
 q=R(X)*R('.065'); C=R(cost);r=R(rec)
 print(X,float(R('2.4')*R('.065')*R('.4325')*(R('.93')*R(X)-R('.0325'))))
 for i in range(5):
  s=t if i<=2 else t**20
  if i<=2:
   H=R('1.28')-R('.14')*s-R('.235')*s*s
   p0=s*s*(R('.083')+R('.043')*s+R('.054975')*s*s)
  else:
   H=a/t**15
   p0=(1-a*a)*t**4+R('1.06')*(R('.75')*a)**2/R('1.7')*(t**4-t**-30)+(j*j+R('.0065'))/R('1.8')*(t**40-t**4)-(j*j-c*c)/R('1.8')*t**4*((t*t if i==3 else l)**18-1)
  F=e+c*(s-1)+(j-c)*(s-l**10)*int(i==4)
  J=R('1.28')-R('.25')*s-H;N=R('.27')+R('.67')*s-F
  U=F-R('.510')*(R('.93')*s+R('.004225'))
  V=N+R('.2205')*s
  T=(s*s-1)*(2*H*J*(r if i==0 else 1)+R('.5209')*s*s-p0)+q*s*(2*r*H*J*int(i!=0)+R('.5354')*s*s-p0) if i<=2 else (s*s-1+q*s)*(2*r*H*J+R('.5239')*s*s+R('.0115')-p0)
  A=2*(s*s-1)*F*N-T-C*s**3+4*U*V
  B=(s*s-1)*N*N-r*J*J*((s*s-1)*int(i>2)+q*s)+2*V*V
  R0=0 if i<2 else 1 if i==2 else R('2.60')+R('1.95')*(s-1)
  LS=[U,8*B-R0**2,A+R0*U] if X=='.46' or i<=2 else [U,B,A+R('.3')*B,2*U**2+R('.15')*A+R('.0225')*B]
  cuts=[[0,R(22,47)],[R(22,47),'.75'],['.75',1],[1,'1.00075'],['1.00074','1.005','1.015','1.022','1.027']][i]
  print(i,[min(bounds(S.cancel(P*t**(30 if i>2 else 0)),[t],[110 if i>2 else 6],[(l0,r0)]) for l0,r0 in zip(cuts,cuts[1:])) for P in LS])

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








l=x;beta=R('.08')+R('.4')*l-R('.3')*l*l;u=R('.2')+R('.15')*l+R('.12')*l*l
C=R('.2401')
D=R('.37')-R('1.171')*C*l*l*u
N=R('.37')*beta-R('.103')*l*l*u
W=(1-R('.04')*l)**2*beta*D**2*u-(1+beta)*(N*D*C*(R('.728')+R('.373')*l*l*u)+R('.04')*l*(R('2.074')+R('.258')*l)*D**2*u+l*l*(R('.381')*C*N+R('.264')*R('.04')*D)**2*u/(4*R('.913')*R('.04')))
for p in [D,N,W]:
 d=S.degree(p,l);print(d)
 for cuts in ([[0,'.9']] if d==4 else [[0,'.3','.6','.8','.9']]):
  print([bounds(p,[l],[d],[(i,j)]) for i,j in zip(cuts,cuts[1:])])
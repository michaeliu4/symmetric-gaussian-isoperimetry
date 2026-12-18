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
 
 assert a.min()>0
 return int(a.min())/div





s=t;q=s*s
def run(P,l,r):
 return bounds(S.expand(P),[s],[S.degree(P,s)],[(R(l),None if r is None else R(r))])

for j,w,theta in [(0,'.745','1.14'),('.14','.710','1.08'),('.21','.66','.79'),('.28','.42',0),('.39','.26',0),('.57','.20',0)]:
 L=[]
 for l,r in [(0,'.4'),('.4','.65'),('.65','.85'),('.85','.96'),('.96','1'),(1,'1.1'),('1.1','1.3'),('1.3','2'),(2,None)]:
  if j=='.57':num=R(w) if R(l)<1 else 0;den=1
  elif R(l)<1:num=16*R(w);den=(1+q)**2*(3+q)
  elif R(l)<2:num=R(w)*(q*q+R(theta)*q*(q-1));den=s**9
  else:num=0;den=1
  wt=R('.003')+R('.104')*q-R('.022')*q*q if R(l)<1 else R('.085')
  denR=R('1.207')+(q-1)*R('1.23' if R(l)<1 else '1.41')+8*(1+s)*(s-1)**2+33*q*R(j)**2
  P=(wt*den+num)*denR-den
  L.append(run(P,l,r))
 print(j,min(L),L)

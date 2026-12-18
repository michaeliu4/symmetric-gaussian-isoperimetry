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
for j,w,theta in [(0,'.72','1.14'),('.21','.655','.8'),('.35','.42',0),('.46',0,0)]:
 for l,r in [(0,'.1'),('.1','.2'),('.2','.4'),('.4','.8'),('.8','.95'),('.95','1'),(1,'1.1'),('1.1','2'),(2,None)]:
  if R(l)<1:num=16*R(w);den=(1+q)**2*(3+q)
  elif R(l)<2:num=R(w)*(q*q+R(theta)*q*(q-1));den=s**9
  else:num=0;den=1
  wt=R('.008')+R('.064')*(q if R(l)<1 else 1)
  denR=R('1.263')+(q-1)*R('1.3' if R(l)<1 else '1.6')+135*(1+s)*(s-1)**2+80*q*R(j)**2
  P=(wt*den+num)*denR-den
  print(j,l,run(P,l,r))
g=R('.90')*t-R('.40')*t**2-R('.24')*t**3+R('.24')*t**4
c=R('.00511');P0=R('.1351')
Pl=P0+S.integrate(S.expand((R('1.1849')+c*t)*g*g),(t,1,t))
for l,r in [(0,'.1'),('.1','.16'),('.16','.2'),('.2','.35'),('.35','.60'),('.60','.85'),('.85',1)]:
 ramp=0 if R(l)<R('.35') else (s-R('.35'))/R('.25') if R(l)<R('.60') else 1
 P=Pl-R('.00042')-R('.0045')*ramp-s*(R('.006')+R('.62')*R('.00805')+R('1.781')*R('.064')*q)
 print('kato',l,run(P,l,r))

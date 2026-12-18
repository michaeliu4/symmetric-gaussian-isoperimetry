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

from sympy.polys.rings import ring
import json

def berncoef(m):
 M=np.zeros((m+1,m+1),object)
 for j in range(m+1):
  for i in range(j+1):
   M[j,i]=(-1)**(j-i)*comb(m,i)*comb(m-i,j-i)
 return M
def recover(G,j):
 arr=np.array(G,dtype=object)[:,:,j]
 for i,m in enumerate(arr.shape):
  arr=np.moveaxis(np.tensordot(berncoef(m-1),arr,axes=(1,i)),0,i)
 return arr
def exact(F,cuts):
 n,Q=F.clear_denoms()
 arr=np.zeros(tuple(k+1 for k in Q.degrees()),object)
 for u,v in Q.items():arr[u]=int(v)
 def rec(arr,n,i):
  if i==len(cuts):return R(min(arr.flat),n)
  cs=cuts[i]
  if arr.shape[i]==1:return rec(arr,n,i+1)
  def cur(l,r):
   M,h=bintrans(arr.shape[i]-1,l,r)
   a=np.moveaxis(np.tensordot(M,arr,axes=(1,i)),0,i)
   return rec(a,n*h,i+1)
  return min(cur(l,r) for l,r in zip(cs,cs[1:]))
 return rec(arr,int(n),0)
def check(G,sg):
 Q,X,B,t=ring('X B t',S.QQ)
 x=R('0.25')+R('0.13')*X;b=R('.22')+R('.03')*B;e=R('.0852')*sg
 c=R('.339') if sg>0 else R('.333')
 cut1=[R(i,13) for i in range(5)];ct=[R(i,16) for i in range(17)]
 cuts=[cut1,[R(0),R(1)],ct]
 H=[]
 for j in range(2):
  A=recover(G,j)
  P=Q.from_dict({k:R(v,10**13) for k,v in np.ndenumerate(A) if v})
  H.append(P);F=P.diff(t);L=F.diff(t)
  if not j:
   bound=4*(1-R('1.414213563')*(1+b*b/6+(R('.01990')+e*c)*b**4)*(1+b*b/2+b**4/8+R('.021')*b**6)+(1+e*b*b)*(b*b+b**4/3+b**6/15))
   lo=exact(bound-P.subs(t,0),cuts)
   assert not F.subs(t,0)
   sl=exact(F,[cut1,[R(0),R(1)],[R('.96'),R('1')]])
   assert sl>R('1.9')
   print('left derivative',float(sl))
   p=1+t*t;D=b*p+2*x*t
   res=4*p**2-4*e*b**3*D+x**2*(p*t*t*L+2*t*F)-(p**3*F.exquo(t)+b*x*(t*t-1)*p*F)-(p**2+b*D)*P
  else:
   assert H[0].subs(t,1)==P.subs(t,0) and 2*H[0].diff(t).subs(t,1)==F.subs(t,0)
   lo=exact(4-P.subs(t,1),cuts)
   y=1-t;v=1+t;p=v*v+y*y;D=b*p+2*x*v*y
   res=4*(v*p**2-e*b**3*v*y*y*D)+x**2*(p*v**3*y*y*(y*y*L/4-y*F/2)+v*v*y**5*F)-(p**3*y/2+b*x*v*(v*v-y*y)*p*y*y/2)*F-v*(p*p+b*y*y*D)*P
  mn=exact(R('.0000012')*p**2*(v if j else 1)-res,cuts)
  assert mn>0
  print('branch',sg,j,res.degrees(),float(lo),float(mn))
  

import sys
from pathlib import Path
data=json.loads(Path(sys.argv[1]).read_text())
assert np.shape(data)==(2,6,5,2,21)
for G,sg in zip(data,[-1,1]):check(G,sg)

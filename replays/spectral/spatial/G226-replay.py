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
G=json.loads(open(__import__('sys').argv[1]).read())
Q,X,B,t=ring('X B t',S.QQ)
x=R('.25')+R('.05')*X;b=R('.25083')+R('.00259')*B
Xhi=R('.164')
P=Q.from_dict({k:R(v,10**13) for k,v in np.ndenumerate(recover(G,0)) if v})
p=P.diff(t).diff(t); f=R('.27')+R('.22')*t;h=R('1.28')-R('.155')*t-R('.235')*t**2
p0=R('.128')-R('.024')*t+R('.1039')*t**2
L=1-b*x*t;delta=t*t-1+b*x*t
C0=(P.diff(X).diff(X)/R('.0025')+2*b*t**3*R('.330232'))
mn=-exact(-C0,[[0,Xhi],[0,1],[R('.94'),1]]);print('C0 upper',float(mn));assert mn<R('.775')
for xx in [0,R('.16396')]:
 T,X,B,t,Y=ring('X B t Y',S.QQ)
 x=R('.25')+R('.05')*X;b=R('.25083')+R('.00259')*B;c=b*b*(1+Y)/2
 P=T.from_dict({(*k,0):R(v,10**13) for k,v in np.ndenumerate(recover(G,0)) if v})
 f=R('.27')+R('.22')*t;h=R('1.28')-R('.155')*t-R('.235')*t**2
 p0=R('.128')-R('.024')*t+R('.1039')*t**2
 L=1-b*x*t;delta=t*t-1+b*x*t
 df=-R('.048384')-R('.08')*R('.258198')+R('.330232')*(R('.258199')-x)-R('.21')*b*b*(1-Y)/2
 F=P-delta*t*t*(p0+df)+(t*t-1)*(f*f-R('.2401')+R('.1078')*c)
 J=delta*h*h
 
 p=(F.diff(t).diff(t)-R('.371'))*L**3-J.diff(t).diff(t)*L**2-2*J.diff(t)*L*b*x-2*J*(b*x)**2
 mn=exact(p,[[xx,xx+R('.00004')],[0,1],[R('.94'),1],[0,1]]);print('ss',xx,float(mn));assert mn>0

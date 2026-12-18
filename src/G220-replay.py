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
def check(G):
 Q,X,B,t=ring('X B t',S.QQ)
 x=R('.25')+R('.05')*X;b=R('.25083')+R('.00259')*B;e=R('.252127725')-b
 cut1=[R(0),R(1)];ct=[R(i,8) for i in range(9)]
 cuts=[cut1,[R(0),R(1)],ct]
 H=[]
 for j in range(2):
  A=recover(G,j)
  P=Q.from_dict({k:R(v,10**13) for k,v in np.ndenumerate(A) if v})
  H.append(P);F=P.diff(t);L=F.diff(t)
  if not j:
   bound=4*(1-R('2.506628275')*R('.5702068025')*(1+b*b/2+b**4/8+R('.02101')*b**6)+R('.252127725')*(b+b**3/3+b**5/15))
   lo=exact(bound-P.subs(t,0),cuts)
   upper=4*(1-R('2.506628274')*R('.57020639')*(1+b*b/2+b**4/8+b**6/48)+R('.25212797')*(b+b**3/3+b**5/15+b**7/(R(105)*(1-R('.065')/9))))
   hi=exact(R('.0000056')+P.subs(t,0)-upper,cuts)
   print('endpoint',float(hi));assert hi>0
   assert not F.subs(t,0)
   p=1+t*t;D=b*p+2*x*t
   res=4*p**2-4*e*D+x**2*(p*t*t*L+2*t*F)-(p**3*F.exquo(t)+b*x*(t*t-1)*p*F)-(p**2+b*D)*P
  else:
   assert H[0].subs(t,1)==P.subs(t,0) and 2*H[0].diff(t).subs(t,1)==F.subs(t,0)
   lo=exact(4-P.subs(t,1),cuts)
   y=1-t;v=1+t;p=v*v+y*y;D=b*p+2*x*v*y
   res=4*(v*p**2-e*v*y*y*D)+x**2*(p*v**3*y*y*(y*y*L/4-y*F/2)+v*v*y**5*F)-(p**3*y/2+b*x*v*(v*v-y*y)*p*y*y/2)*F-v*(p*p+b*y*y*D)*P
  den=p*p*(1+t if j else 1)
  mn=exact(res,cuts)
  print('branch',j,res.degrees(),float(lo),float(mn))
  for A0 in (res,res.diff(X)/R('.05')):
   print(float(exact(A0,cuts)),float(exact(-A0,cuts)))
  assert lo>0 and mn>0
  assert exact(R('.00000064')*den-res,cuts)>0
  for sg in [-1,1]:assert exact(R('.00000026')*den+sg*res.diff(X)/R('.05'),cuts)>0
  assert not P.subs(t,j).diff(X)


 return H[0]

def crit(G):
 Q,X,W,s,y=ring('X W s y',S.QQ)
 x=R('.25')+R('.05')*X;b=R('.25083')+R('.00259')*W
 P=Q.from_dict({(i,j,k,0):R(v,10**13) for (i,j,k),v in np.ndenumerate(recover(G,0)) if v})
 B=b*b*y; h=R('1.28')-R('.155')*s-R('.235')*s**2; f=R('.27')+R('.22')*s
 v=b*x;q=s*s;L=1-v*s;delta=q-1+v*s
 du=-R('.048384')-R('.08')*R('.258198')-R('.21')*b*b*(1-y)
 D=du-R('.035')*(x-R('.258199'))
 G=q*(R('.128')-R('.024')*s+R('.1039')*q+D)
 J=delta*h*h
 O=P-delta*G
 ds=(O.diff(s).diff(s)+2*(f*f-R('.2401')+R('.1078')*B)+R('1.76')*s*f+R('.0968')*(q-1))*L**3-(J.diff(s).diff(s)*L**2+2*v*J.diff(s)*L+2*v*v*J)
 dx=(O.diff(X)*20)*L**2-b*s*h*h*(L+delta)
 t=s-(1-b*R('.258198')/2+R('.00054'))
 c=R('.00225')+R('.0027')*(1-y)-R('.50')*t-R('.65')*t*t+R('.47')*(x-R('.258198'))
 xmin=R('.16396');xmax=R('.16398')
 for name,Z,cx in [('sx',ds-R('.396')*L**3,[xmin,xmax]),('dx',dx-(c+R('.0002'))*L**2,[xmin,R(1)])]:
    cuts=[cx,[0,1],[R('.94'),R(1)],[R('.5'),R(1)]]
    mn=exact(Z,cuts);print(name,Z.degrees(),float(mn),flush=True);assert mn>0

import sys
from pathlib import Path
g=json.loads(Path(sys.argv[1]).read_text());check(g);crit(g)

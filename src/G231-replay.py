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

from math import prod
def tp(t,a,m):return sum((t-1)**k*S.binomial(R(a),k) for k in range(m+1))
def radial(G,h):
 T,X,B,Y,t=ring('X B Y t',S.QQ)
 P=T.from_dict({(i,j,0,l):v/10**13 for (i,j,l),u in np.ndenumerate(recover(G,1)) if (v:=R(u))})
 P=sum(T.from_dict({(i,j,0,0):v})*(t-1)**k*(t+1)**(26-k) for (i,j,_,k),v in P.items())
 x=R('.14')+R('.11')*X;b=R('.25083')+R('.00259')*B;y=(1+Y)/2;c=b*b*y
 e=R('.49')-R('.11')*c-R('.0275')*c**2-R('.01375')*c**3
 f=R('.27')+R('.22')*t+h*R('.35')*(t-R('1.015'))
 Ct=R('.003')*(1+t)*(t-(1-R('.12671')*x))**2
 d=t*t+b*x*t-1
 df=-R('.06631')-R('.08')*(x-R('.25'))-R('.21')*b*b*(1-y)
 A=R('.0549')/R('1.82');D=R('1.06')*R('.623')**2/R('1.58');C=(R('.57')**2-R('.22')**2)/R('1.82')
 t0=R(int(1.015**1.82*1e9),10**9)
 assert t0**50<R('1.015')**91
 p=df+tp(t,'.18',7)*(R('.2079')-A+D-h*C*t0)+(A+h*C)*t*t-D*tp(t,'-1.4',8)
 F=(t*t-1)*(f*f-e*e)+2*c*e*(f-e)-R('.0000003')
 bot=(1-b*x*t)*(1+t)**26/2**26
 num=P*(1-b*x*t)/2**26+(F-Ct-d*p)*bot-d*R('.89')**2*tp(t,'-1.4',8)*(1+t)**26/2**26
 return num,bot,(X,B,Y,t)

CCH=[[501754, 12433, 82767, 89, 2453, -71, -809137, -18227, -64226, -273, -1039, 0, 329731, 0, -4046, 0, -189, 0],[585957, 12707, 774634, 128573, 279892, 3283, -66953, -5037, -873747, -19653, -657247, 9465, -70974, -36929, -1942, 22613, 324630, 1532, -28254, -15609, -38404, 49087, 12083, -30059]]
def fitR(X,Y,t,h,cc=CCH):
 from itertools import product
 S=(t-(R('1.015') if h else 1))/(R('.125') if h else R('.015'))
 return sum(X**i*S**j*Y**k*R(c,10**8) for c,(i,j,k) in zip(cc[h],product(range(3),range(4 if h else 3),range(2))))
def do(G):
 for h in (0,1):
  num,bot,(X,B,Y,t)=radial(G,h)
  F=fitR(X,Y,t,h)
  cts=[[R(0),R('1')]]+[[R(0),R(1)]]*2+[[R('1.015'),R('1.14')] if h else [R(1),R('1.015')]]
  p=num-bot*F
  mn=exact(p,cts);print('score',h,p.degrees(),float(mn),flush=True);assert mn>0
def ap(s,x,y,h,e):
 k=h*(s-R('1.015'))
 return R('.46095')+R('1.075')*(s-1)-R('.296')*k-R('.32')*k*k+(R('.046')+R('.200')*(s-1))*(x-R('.3'))+R('.0134')*(1-y)-R('.268')*e+R('1.2')*s*e*e
def bound(h):
 Q,x,s,y,e=ring('x s y e',S.QQ)
 d=1-R('.25342')*s*x
 hl=R('.89')*tp(s,'-.70',6);dh=R('1.28')-R('.35')*s*(1-R('.125')*s)-R('.89')*tp(s,'-.70',7)
 df=-R('.07364')+R('.08')*(R('.25')-x)+R('.21')*R('.25083')**2*(y-R('.5'))
 A=R('.0549')/R('1.82');D=R('1.06')*R('.623')**2/R('1.58');C=(R('.57')**2-R('.22')**2)/R('1.82')
 t0=R(int(1.015**1.82*1e9)+1,10**9)
 assert t0**50>R('1.015')**91
 p=df+tp(s,'.18',6)*(R('.2079')-A+D-h*C*t0)+(A+h*C)*s*s-D*tp(s,'-1.4',8)
 ph=s*s*(R('.67')**2+R('.35')**2*(1-R('.125')*s))
 AA=d*(ap(s,x,y,h,e)-ph+p+s*(R('.12')+R('.28')*e-R('1.2')*e*e))-dh*(2*hl+dh*e)
 cts=[[R('.14'),R('.25')],[R('1.015'),R('1.14')] if h else [R(1),R('1.015')],[R('.5'),R(1)],[R(0),R('.19')]]
 mn=exact(AA,cts);print('A',h,AA.degrees(),float(mn));assert mn>0
for h in (0,1):bound(h)

import sys
from pathlib import Path
do(json.loads(open(__import__('sys').argv[1]).read()))

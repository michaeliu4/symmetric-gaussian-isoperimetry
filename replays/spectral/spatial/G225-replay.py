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

def ctrl(P,cuts):
 n=tuple(map(max,zip(*(p.degrees() for p in P))))
 arr=np.zeros((len(P),)+tuple(k+1 for k in n),object)
 for h,p in enumerate(P):
  d,q=p.clear_denoms()
  for u,v in q.items():arr[(h,)+u]=int(v)
  den=int(d)
  for i,(l,r) in enumerate(cuts):
   M,m=bintrans(n[i],R(l),R(r))
   arr[h]=np.moveaxis(np.tensordot(M,arr[h],axes=(1,i)),0,i)
   den*=m
  arr[h]=arr[h]*10**12//den
 assert max(abs(int(v)) for v in arr.flat)<2*10**12
 val=arr.astype(np.int64)
 assert abs(val).max()<2*10**12
 return val
def cut(arr,i):
 a=np.moveaxis(arr,i,0);v=a.copy();w=a.copy()
 for k in range(1,len(a)):
  a=(a[1:]+a[:-1])//2
  v[k]=a[0];w[-1-k]=a[-1]
 return np.moveaxis(v,0,i),np.moveaxis(w,0,i)
def go(arr,names,weights):
 count=0;hmax=0;worst=10**12
 def rec(arr,weights,box,dep=0):
  nonlocal count,hmax,worst
  count+=1;hmax=max(hmax,dep)
  A,B,C=arr;B=np.minimum(B,0)
  assert C.min()>10**8
  score=A-((((-B)//1000+1)**2)//(C//1000000)+1)
  if score.min()>0:
   worst=min(worst,int(score.min()))
   return
  if dep>35 or count>10000:
   print('fail',dep,box,np.unravel_index(score.argmin(),score.shape),score.min(),flush=True)
   raise ArithmeticError()
  i=np.argmax(weights)
  weights=list(weights);weights[i]/=2
  u,v=cut(arr,i+1)
  a,b=box[i]
  for side,ab in zip([u,v],[(a,(a+b)/2),((a+b)/2,b)]):
   bm=list(box);bm[i]=ab
   rec(side,weights,bm,dep+1)
 rec(arr,weights,names)
 print('cert',arr.shape,count,hmax,worst,flush=True)

d0=R
u=d0('.258198');u0=d0('.2582')
T=lambda x: (x-u0)/(d0('.38')-u0)*(d0('1.35')-d0('.35')*(x-u0)/(d0('.38')-u0))
Q,x,s,y,j,b=ring('x s y j b',S.QQ)
tau=T(x);z0=d0('.93')+d0('.03')*tau;z=d0('.25')+(1-j)*(z0-d0('.25'));q=s*s
eta=1-(1-j)**2*(1+(d0('.18')+d0('.40')*(1-j)+d0('.30')*(1-j)**4)*j)
B=b*b*y;v=b*x*s;p=s*z+B;e=R('.49')-R('.11')*B
CCH=[[25856,-6996,15408,-218,1127,-73,-50715,-7143,-33989,-107,-596,0,42007,0,-894,0,-23,0],[41375,-7287,85729,131272,169611,-5045,-58502,0,-85296,-7250,-330920,-893,-47981,0,3539,0,41091,0,-7849,0,-1534,0,215,0]]
def fitR(X,Y,t,h,cc=CCH):
 from itertools import product
 S=(t-(R('1.015') if h else 1))/(R('.125') if h else R('.015'))
 return sum(X**i*S**j*Y**k*R(c,10**8) for c,(i,j,k) in zip(cc[h],product(range(3),range(4 if h else 3),range(2))))
def ap(s,x,y,h,e):
 k=h*(s-R('1.015'))
 return R('.46095')+R('1.075')*(s-1)-R('.296')*k-R('.32')*k*k+(R('.046')+R('.200')*(s-1))*(x-R('.3'))+R('.0134')*(1-y)-R('.268')*e+R('1.2')*s*e*e

def verify(h,mode):
 d=j if mode!=0 else Q.zero
 z=R('.25')+(1-d)*(z0-R('.25'))
 eta=1-(1-d)**2*(1+(R('.18')+R('.40')*(1-d)+R('.30')*(1-d)**4)*d)
 p=s*z+B;e=R('.49')-R('.11')*B
 fl=R('.27')+R('.22')*s+h*R('.35')*(s-R('1.015'))
 df=R('.390')+R('.67')*s-fl;f=fl+df*eta;g=f-R('.515')*p
 U=R('1.2155')-R('1.885')*(y-R('.90'))-z*z
 d0=x*z-b*y
 D=x-u
 rad=fitR((x-R('.25820'))/R('.0418'),2*y-1,s,h)
 shift=-s**3*(z0-z)*(R('2.4')-(1-tau)*(R('.65')-3*(z0-z)))*b*d0
 mix=eta*(-(q-1+v)*ap(s,x,y,h,eta)+df*((q-1)*(2*fl+eta*df)+2*B*R('.4827')))
 L=q*((R('.214')-R('.69')*(s-1)+R('2.54')*(s-1)**2)*d0*d0-R('.0625')*D**2*U)+U*(rad+shift+mix)
 a=2*g*g+B*(R('.515')-e)**2
 r=2*g*p-B*R('.0323')
 c=2*p*p+B
 cuts=[('.25820','.30'),('1.015','1.14') if h else ('1','1.015'),('.5','.98614'),('0','.14'),('.25083','.25342')]
 if mode==0:
  cuts[0]=('.25820','.269')
  low=rad-q*R('.0625')*D**2
  lmn=ctrl([low],cuts).min();print('pure lower',h,lmn);assert lmn>0
  cuts[0]=('.269','.30')
  arr=ctrl([L],cuts);print('pure',h,arr.shape,arr.min(),flush=True);assert arr.min()>0
 elif mode==1:
  names=[list(map(float,cs)) for cs in cuts]
  arr=ctrl([(L+U*a)/2,U*r/2,U*c/2],cuts)
  go(arr,names,[1.,2.2 if h else .4,2.3,4.,.10])
 else:
  shift=-s**3*(z0-z)*R('2.4')*b*x*z
  mix=eta*(-(q-1+v)*(ap(s,x,y,h,0)+R('.16')*eta)+df*((q-1)*(2*fl+eta*df)+2*B*R('.4827')))
  L=rad+shift+mix+2*g**2-q*R('.0625')*D**2
  cuts[3]=('.14','1')
  arr=ctrl([L,g],cuts);print('outer',h,arr.shape,arr[0].min(),arr[1].min(),flush=True);assert arr.min()>0
for mode in (0,2,1):
 for h in (0,1):verify(h,mode)

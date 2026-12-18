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
fl=R('.27')+R('.22')*s;df=R('.12')+R('.45')*s;f=fl+df*eta
g=f-R('.515')*p
t=s-1+b*u/2-R('.00054');D=x-u
U=R('1.2155')-R('1.885')*(y-R('.90'))-z*z
d=x*z-b*y
rad=R('.106')*(b*(u*(s-t)-b*y))**2+R('.19')*(R('.995')*t*t-R('.0000001'))+D*(R('.00225')+R('.0027')*(1-y)-R('.50')*t-R('.65')*t*t+R('.234')*D)-R('.0000006')
hl=R('1.28')-R('.155')*s-R('.235')*q;dh=R('.27875')*q-R('.195')*s
shift=-s**3*(z0-z)*(R('2.4')-(1-tau)*(R('.65')-3*(z0-z)))*b*d
L=q*(R('.1802')*d*d-R('.0625')*D**2*U)+U*(rad+shift+eta*df*((q-1)*(2*fl+eta*df)+2*B*R('.4827')))
a=2*g*g+B*(R('.515')-e)**2
r=2*g*p-B*R('.0323')
c=2*p*p+B
def pol(mode):
 Df=-R('.06903')-R('.21')*b*b*(1-y) if mode else -R('.07630')+R('.21')*b*b*(y-R('.50'))
 Df-=R('.035')*D
 psi=R('.12')+R('.28')*eta-R('1.2')*eta**2+(R('1.6')*eta**3 if mode else 0)
 A=dh*(2*hl+eta*dh)+(1-v)*q*(R('.67')**2+R('.35')**2*(1-R('.125')*s)-R('.128')+R('.024')*s-R('.1039')*q-Df-psi)
 W=(1-v)*U
 return [(1-v)*L-(q-1+v)*eta*A*U+W*a,W*r,W*c]
def play(mode):
 cuts=[('.25820','.30'),('.94','1'),('.5','.98614'),('0','.14'),('.25083','.25342')]
 names=[list(map(float,cs)) for cs in cuts]
 arr=ctrl(pol(mode),cuts)
 print('coeff',arr.shape,flush=True)
 go(arr,names,[1.,.8,2.3,4.,.10])
def outer(mode):
 si=-s**3*(z0-z)*R('2.4')*b*x*z
 Df=-R('.06903')-R('.21')*b*b*(1-y) if mode else -R('.07630')+R('.21')*b*b*(y-R('.50'))
 Df-=R('.035')*D
 psi=R('.15') if mode else 0
 A=dh*(2*hl+eta*dh)+(1-v)*q*(R('.67')**2+R('.35')**2*(1-R('.125')*s)-R('.128')+R('.024')*s-R('.1039')*q-Df-psi)
 F=(1-v)*(rad+si+eta*df*((q-1)*(2*fl+eta*df)+2*B*R('.4827'))+2*g*g-q*R('.0625')*D**2)-(q-1+v)*eta*A
 cuts=[('.25820','.30'),('.94','1'),('.5','.98614'),('.14','1'),('.25083','.25342')]
 arr=ctrl([F,g],cuts)
 print('outer',arr.shape,arr[0].min(),arr[1].min(),flush=True)
 assert arr.min()>0
outer(0);outer(1)
play(0);play(1)

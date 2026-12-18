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

d0=R
u=d0('.258198');u0=d0('.2582')
T=lambda x: (x-u0)/(d0('.38')-u0)*(d0('1.35')-d0('.35')*(x-u0)/(d0('.38')-u0))

CCH=[[18068,-17859,-19437,-316,502,-73,47571,-13671,-76740,-205,-1298,0,135293,0,-4122,0,-70,0],[-2313,-18248,-249870,130800,113531,-5053,-50395,0,-30449,-13876,-733443,-1709,-102303,0,7567,0,131109,0,-35574,0,-4414,0,677,0]]
def fitR(X,Y,t,h,cc=CCH):
 from itertools import product
 S=(t-(R('1.015') if h else 1))/(R('.125') if h else R('.015'))
 return sum(X**i*S**j*Y**k*R(c,10**8) for c,(i,j,k) in zip(cc[h],product(range(3),range(4 if h else 3),range(2))))
def ap(s,x,y,h,e):
 k=h*(s-R('1.015'))
 return R('.46095')+R('1.075')*(s-1)-R('.296')*k-R('.32')*k*k+(R('.046')+R('.200')*(s-1))*(x-R('.3'))+R('.0134')*(1-y)-R('.268')*e+R('1.2')*s*e*e

def proof(h,xhi,upper):
 Q,x,s,y,j=ring('x s y j',S.QQ)
 d=j if not upper else Q.zero
 tau=T(x);z0=d0('.93')+d0('.03')*tau;z=d0('.25')+(1-d)*(z0-d0('.25'));q=s*s
 eta=1-(1-d)**2*(1+(d0('.18')+d0('.40')*(1-d)+d0('.30')*(1-d)**4)*d)
 fl=R('.27')+R('.22')*s+h*R('.35')*(s-R('1.015'))
 df=R('.390')+R('.67')*s-fl
 rad=fitR((x-R('.30'))/R('.08'),2*y-1,s,h)-R('.003')*(1+s)*((s-1+R('.12671')*x)**2-(s-R('.967'))**2)
 mean=0
 if not upper:
  wc=R('.0053')+R('.14')*(x-R('.30'))+R('.03')*(R('.98614')-y)+(s-R('1.015'))*d*R('.86')-R('.018')*(s-R('1.015'))
  mean=4*wc*(fl+eta*df-R('.515')*(s*z+R('.06423')*y))-2*wc*wc+R('.25083')**2*y*(R('.025')+R('.11')*R('.25083')**2*y)**2
 delta=q-1+R('.25342')*s*x
 mix=eta*(-delta*ap(s,x,y,h,eta)+df*((q-1)*(2*fl+eta*df)+2*R('.25083')**2*y*R('.4827')))
 D=x*z-R('.25342')*y
 shift=-s**3*(z0-z)*(R('2.4')-(1-tau)*(R('.65')-3*(z0-z)))*(R('.252')*x*z-R('.252')**2*y+R('.00041'))
 M=R('1.2155')-R('1.885')*(y-R('.90'))
 U=M-z*z
 wx=R('1.61')+R('2.38')*(q-1)+R('3.8')*(1+s)*(s-1)**2
 xi=R('.470')-R('3.50')*(x-R('.30'))-R('.75')*(s-1)
 al=R('.658')-R('.85')*(s-1) if xhi else R('.672')-R('.825')*(s-1)
 coef=al-xi+R('.04675')*q
 lo=(rad+mean+mix+shift)*U+q*D*D*coef
 high=lo-q*R('.0625')*(x-u)**2*U
 De=xi+R('.12')*q
 V=high*De-U*R('.04')**2*(q-wx*De)
 W=lo-(1-2*xi)**2*U*((R('1.33')-z*z) if xhi else U)/R('31.46')/R('1.40' if xhi else '1.64')**2
 cts=[[R('.34'),R('.38')] if xhi else [R('.30'),R('.34')],[R('1.015'),R('1.14')] if h else [R(1),R('1.015')],[R('.5'),R('.98614')],[R(0),R('.09')]]
 for name,v in [('W',W),('V',V),('U',high)]:
  mn=exact(v,cts)
  print(h,xhi,upper,name,v.degrees(),float(mn),flush=True); assert mn>0
for h in (0,1):
 for xhi in (0,1):
  for upper in (1,0):proof(h,xhi,upper)

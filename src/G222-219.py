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


def proof(arm):
 Q,x,s,j,y=ring('x s j y',S.QQ)
 d=j
 tau=T(x);z0=R('.93')+R('.03')*tau;z=R('.25')+(1-d)*(z0-R('.25'));q=s*s
 eta=1-(1-d)**2*(1+(d0('.18')+d0('.40')*(1-d)+d0('.30')*(1-d)**4)*d)
 fl=R('.27')+R('.22')*s+(R('.35')*(s-R('1.015')) if arm==2 else 0)
 df=R('.390')+R('.67')*s-fl
 if arm==0:
  rad=R('.000035')+R('.22')*(x-R('.30'))**2+(1-s)*(R('.007')+R('.55')*(x-R('.30')))+R('.10')*(1-s)**2
  Z=(R('.377')+R('.8')*(s-R('.94')))*(1-q)-(R('.469')+R('.05')*(x-R('.30'))-R('.90')*(1-s)+R('.012')*eta)*R('.25342')*x*s
 else:
  rad=fitR((x-R('.30'))/R('.08'),2*y-1,s,arm-1)-R('.003')*(1+s)*((s-1+R('.12671')*x)**2-(s-R('.967'))**2)
  Z=-(q-1+R('.25342')*s*x)*(ap(s,x,y,arm-1,eta)+R('.001'))
 mean=fl+eta*df-R('.515')*(s*z+R('.06423')*y)
 mix=eta*(Z+df*((q-1)*(2*fl+eta*df)+2*R('.25083')**2*y*R('.4827')))
 shift=-s**3*(z0-z)*(R('2.4')-(1-tau)*(R('.65')-3*(z0-z)))*(R('.252')*x*z-R('.252')**2*y+R('.00041'))
 score=rad+mix+shift+2*mean**2-q*R('.0625')*(x-u)**2
 ss=[R('.94'),1,R('1.015'),R('1.14')]
 cts=[[R('.30'),R('.38')],ss[arm:arm+2],[R('.06'),R('.14')],[R('.5'),R('.84')] if mode==0 else [R('.84'),R('.98614')]]
 D=x*z-R('.25342')*y
 U=(R('1.33') if mode==0 else R('1.2155')-R('1.885')*(y-R('.90')))-z*z
 wx=R('1.61')+R('2.38')*(q-1)+R('3.8')*(1+s)*(s-1)**2
 xi=R('.300')-R('2.25')*(x-R('.30'))-R('.25')*(s-1)
 al=R('.635') if arm==0 else R('.655')-R('.85')*(s-1)
 coef=al-xi+R('.04675')*q
 hi=score*U+q*D*D*coef
 lo=hi+q*R('.0625')*(x-u)**2*U
 De=xi+R('.12')*q
 V=hi*De-U*R('.04')**2*(q-wx*De)
 W=lo-(1-2*xi)**2*U**2/R('31.46')/R('1.36')**2
 for name,v in [('mean',mean),('W',W),('V',V),('U',hi)]:
  mn=exact(v,cts)
  print(arm,mode,name,v.degrees(),float(mn),flush=True);assert mn>0
for arm in (0,1,2):
 for mode in (0,1):proof(arm)

def exterior(arm,far):
 Q,x,s,j,y=ring('x s j y',S.QQ)
 d=j
 tau=T(x);z0=R('.93')+R('.03')*tau;z=R('.25')+(1-d)*(z0-R('.25'));q=s*s
 eta=1-(1-d)**2*(1+(d0('.18')+d0('.40')*(1-d)+d0('.30')*(1-d)**4)*d)
 fl=R('.27')+R('.22')*s+(R('.35')*(s-R('1.015')) if arm==2 else 0)
 df=R('.390')+R('.67')*s-fl
 if arm==0:
  rad=R('.000035')+R('.22')*(x-R('.30'))**2+(1-s)*(R('.007')+R('.55')*(x-R('.30')))+R('.10')*(1-s)**2
  Z=(R('.377')+R('.8')*(s-R('.94')))*(1-q)-(R('.469')+R('.05')*(x-R('.30'))-R('.90')*(1-s)+R('.13')*eta)*R('.25342')*x*s
 else:
  rad=fitR((x-R('.30'))/R('.08'),2*y-1,s,arm-1)-R('.003')*(1+s)*((s-1+R('.12671')*x)**2-(s-R('.967'))**2)
  Z=-(q-1+R('.25342')*s*x)*(ap(s,x,y,arm-1,0)+R('.16')*eta)
 mean=fl+eta*df-R('.515')*(s*z+R('.06423')*y)
 mix=eta*(Z+df*((q-1)*(2*fl+eta*df)+2*R('.25083')**2*y*R('.4827')))
 shift=-s**3*(z0-z)*(R('2.4')-(1-tau)*(R('.65')-3*(z0-z)))*(R('.252')*x*z-R('.252')**2*y+R('.00065'))
 if far:shift=-s**3*(z0-z)*R('2.4')*R('.25342')*x*z
 score=rad+mix+shift+2*mean**2-q*R('.0625')*(x-u)**2
 ss=[R('.94'),1,R('1.015'),R('1.14')]
 cts=[[R('.30'),R('.38')],ss[arm:arm+2],[R('.30'),R(1)] if far else [R('.14'),R('.30')],[R('.5'),R('.98614')]]
 for name,v in [('mean',mean),('score',score)]:
  mn=exact(v,cts)
  print(arm,'outer',far,name,v.degrees(),float(mn),flush=True);assert mn>0
for arm in (0,1,2):
 for far in (0,1):exterior(arm,far)

def tp(t,a,m):return sum((t-1)**k*S.binomial(R(a),k) for k in range(m+1))
def ap(s,x,y,h,e):
 k=h*(s-R('1.015'))
 return R('.46095')+R('1.075')*(s-1)-R('.296')*k-R('.32')*k*k+(R('.046')+R('.200')*(s-1))*(x-R('.3'))+R('.0134')*(1-y)-R('.268')*e+R('1.2')*s*e*e
def bound(h):
 Q,x,s,y,e=ring('x s y e',S.QQ)
 d=1-R('.25342')*s*x
 hl=R('.89')*tp(s,'-.70',6);dh=R('1.28')-R('.35')*s*(1-R('.125')*s)-R('.89')*tp(s,'-.70',7)
 df=-R('.07777')+R('.21')*R('.25083')**2*(y-R('.5'))
 A=R('.0549')/R('1.82');D=R('1.06')*R('.623')**2/R('1.58');C=(R('.57')**2-R('.22')**2)/R('1.82')
 t0=R(int(1.015**1.82*1e9)+1,10**9)
 assert t0**50>R('1.015')**91
 p=df+tp(s,'.18',6)*(R('.2079')-A+D-h*C*t0)+(A+h*C)*s*s-D*tp(s,'-1.4',8)
 ph=s*s*(R('.67')**2+R('.35')**2*(1-R('.125')*s))
 AA=d*(ap(s,x,y,h,e)+R('.001')-ph+p+s*(R('.12')+R('.28')*e-R('1.2')*e*e))-dh*(2*hl+dh*e)
 cts=[[R('.30'),R('.38')],[R('1.015'),R('1.14')] if h else [R(1),R('1.015')],[R('.5'),R(1)],[R(0),R('.20')]]
 mn=exact(AA,cts);print('A',h,AA.degrees(),float(mn));assert mn>0
for h in (0,1):bound(h)

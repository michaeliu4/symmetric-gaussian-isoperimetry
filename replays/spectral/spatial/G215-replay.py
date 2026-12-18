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
def lower(x,s,y,d,h0=d0('.145'),h1=d0('1.55')):
 tau=T(x);z0=d0('.93')+d0('.03')*tau;z=d0('.25')+(1-d)*(z0-d0('.25'));q=s*s
 eta=1-(1-d)**2*(1+(d0('.18')+d0('.40')*(1-d)+d0('.30')*(1-d)**4)*d)
 A=d0('.27')+d0('.22')*s+eta*(d0('.12')+d0('.45')*s)-d0('.515')*(s*z+d0('.06423')*y)
 R=d0('.000035')+d0('.22')*(x-d0('.30'))**2+(1-s)*(d0('.007')+d0('.55')*(x-d0('.30')))+d0('.10')*(1-s)**2
 U=(d0('.377')+d0('.8')*(s-d0('.94')))*(1-q)-(d0('.469')+d0('.05')*(x-d0('.30'))-d0('.90')*(1-s))*d0('.25342')*x*s
 mix=eta*(U+(d0('.12')+d0('.45')*s)*((q-1)*(2*(d0('.27')+d0('.22')*s)+eta*(d0('.12')+d0('.45')*s))+2*d0('.25083')**2*y*d0('.4827')))
 D=x*z-d0('.25342')*y
 shift=-s**3*(z0-z)*(d0('2.4')-(1-tau)*(d0('.65')-3*(z0-z)))*(d0('.252')*x*z-d0('.252')**2*y+d0('.00041'))
 h=h0+h1*(x-d0('.30'))
 v=2*h*D-h*h*(d0('2.84')-d0('1.8')*y-z*z)
 r=R+mix+shift+q*(d0('.137')*v-d0('.0625')*(x-u)**2)
 return r+d0('.25083')**2*y*(d0('.025')+d0('.11')*d0('.25083')**2*y)**2,A

Q,x,s,y,j=ring('x s y j',S.QQ)
R0,A=lower(x,s,y,j)
w=R('.0052')+R('.17')*(x-R('.30'))+R('.03')*(R('.986')-y)+R('.06')*(1-s)
V=R0+4*w*A-2*w*w
cuts=[[R('.30'),R('.38')],[R('.94'),R(1)],[R('.5'),R('.98614')],[R(0),R('.09')]]
mn=exact(V,cuts);print('W',V.degrees(),float(mn));assert mn>0
q=s*s
dh=R('.27875')*q-R('.195')*s
hl=R('1.28')-R('.155')*s-R('.235')*q
for lower,c,eta,df,psi,U in [
 (True,R('.25083'),0,-R('.0705'),R('.141'),R('.377')+R('.8')*(s-R('.94'))),
 (False,R('.25342'),R('.13'),-R('.07777'),R('.12'),R('.469')+R('.05')*(x-R('.30'))-R('.90')*(1-s))]:
    P=R('.67')**2+R('.35')**2*(1-R('.125')*s)-R('.128')+R('.024')*s-R('.1039')*q-df-psi
    U1=(dh*(2*hl+eta*dh)+(q*P-U)*(1-c*s*x))*(1 if lower else -1)
    mn=exact(U1,cuts);print('a',float(mn));assert mn>0

hi=(R0-R('.25083')**2*y*(R('.025')+R('.11')*R('.25083')**2*y)**2).subs(j,0)
print('upper',hi.degrees(),float(exact(hi,cuts)));assert exact(hi,cuts)>0

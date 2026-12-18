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

def controls(P,cuts):
 deg=tuple(map(max,zip(*(q.degrees() for q in P))))
 factors=[bintrans(n,l,r) for n,(l,r) in zip(deg,cuts)]
 d=[]
 for q in P:
  r,Q=q.clear_denoms()
  V=np.zeros(tuple(k+1 for k in deg),object);r=int(r)
  for ix,v in Q.items():V[ix]=int(v)
  for h,(M,D) in enumerate(factors):
   V=np.moveaxis(np.tensordot(M,V,axes=(1,h)),0,h)
   r*=D
  d.append((V,r))
 A,V=d[0];B,W=d[1];C,J=d[2]
 assert min(C.flat)>0
 left=4*W**2*A*C
 right=V*J*np.minimum(B,0)**2
 return min((A/V).flat),max((right/left).flat),min((left-right).flat)>0

from sys import argv
Tc,X,Z,Y,s=ring('X Z Y s',S.QQ)
c=R
b=c('.25083')+c('.00259')*Z;y=Y;B=b*b*y;q=s*s
e=c('.49')-c('.11')*B-c('.0275')*B**2-c('.01375')*B**3

from functools import lru_cache
def ratpow(base,expo,up=1):
 a=int(1e10*float(base)**float(expo))
 if up>0:a+=1
 w=c(a,10**10)
 assert up*(w**expo.q-base**expo.p)>0
 return w
def tpower(s,expo,sg):
 t=(s-c('1.47'))/c('1.47');scale=ratpow(c('1.47'),expo,sg)
 rem=c('.0000003')
 return scale*sum(S.binomial(expo,k)*t**k for k in range(12))+sg*rem
A=c('.0549')/c('1.82');D=c('1.06')*c('.623')**2/c('1.58')
C=(c('.57')**2-c('.22')**2)/c('1.82')
for i in (2,):
 G=json.loads(open(argv[i]).read());n=len(G[0][0][0])-1
 T=Tc.from_dict({(j,k,0,m):c(v,10**13) for (j,k,m),v in np.ndenumerate(recover(G,1)) if v})
 C1=(1+s)*c('.4')
 P=sum(Tc.from_dict({(j,k,0,0):v})*((s-1)*c('.4'))**m*C1**(n-m) for (j,k,_,m),v in T.items())
 x0,x1=[(140,250),(250,300)][i-1]
 x=c(x0,1000)+c(x1-x0,1000)*X
 v=b*x;d=q+v*s-1;L=1-v*s
 for row in [2]:
  lx=[0,0,c('.164')][row];ux=[1,c('.164'),1][row]
  dc=c('.25')-x if row==0 else (c('.000002') if row==1 else x-c('.258198'))
  xc=(x-c('.2582'))/c('.1218')
  tau=xc*(c('1.35')-c('.35')*xc) if row>=2 else Tc.zero
  ze=c('.68')+c('.03')*tau
  z=c('.25')+ze
  pm=s*z+B
  Df=(-c('.06631')+c('.08')*(c('.25')-x) if row==0 else -c('.06631')-c('.330')*(x-c('.25')) if row==1 else -c('.06903')-c('.035')*(x-c('.258198')))-c('.21')*b*b*(1-y)
  for arm,(sl,sr) in enumerate([('1.14','1.18'),('1.18','1.36'),('1.36','1.55'),('1.55','1.8')]):
   zc=s-c('1.18') if arm else Tc.zero
   E=(c('.65')**2-c('.57')**2)/c('1.82') if arm else c(0)
   offset=c('.2079')-A+D-C*ratpow(c('1.015'),c('1.82'),-1)-E*ratpow(c('1.18'),c('1.82'),-1)
   assert offset>0
   PL=Df+offset*tpower(s,c('.18'),1)+(A+C+E)*q-D*tpower(s,-c('1.40'),-1)
   h2=c('.89')**2*tpower(s,-c('1.40'),1)
   f=c('.27')+c('.22')*s+c('.35')*(s-c('1.015'))+c('.08')*zc
   df=c('.39')+c('.67')*s+c('.065')*zc-f
   hH=c('1.28')-c('.35')*s*(1-s/8)
   PH=q*(c('.67')**2+c('.35')**2*(1-s/8))+s*(c('.735')**2-c('.67')**2)*zc
   F=f-c('.515')*pm
   U=c('.027')*(zc if arm<3 else c('.37'))*(pm*(q-1)+B)
   R1=c('.061')*q*dc**2
   w=c('3.5')*(x-c('.25820')) if row==2 else Tc.zero
   mu=c('.247') if arm<2 else c('.247')-c('.50')*(s-c('1.36')) if arm==2 else c('.608')*(c('1.8')-s)
   aa=c('.00052') if arm<2 else c('.0025')
   for yl,yr in [('.50','.85'),('.85','.98614')]:
    M=c('1.302') if yl=='.50' else c('1.2155')-c('1.885')*(y-c('.90'))
    ang=mu*q*(2*w*(x*z-b*y)-w*w*(M-z*z))-aa*(M-z*z)
    adiff=mu*q*2*w*ze*(x+w*z)+aa*2*z*ze
    debit=c('.098')*q*(c('.027')+c('.088')*(s-c('1.14')))
    score=(q-1)*(f*f-e*e)+2*B*e*(f-e)-c('.003')*(1+s)*(s-1+c('.12671')*x)**2+U-R1+ang
    core=P*L+C1**n*(L*score-d*(h2+L*PL))
    A1=2*df*((q-1)*f+B*e)-c('2.4')*s**3*b*ze*(x*z-b*y)-2*U-debit-adiff
    A2=df**2*(q-1)-d*c('.12')*s
    gain=df+c('.515')*s*c('.68')*ze
    mix=core
    i1=C1**n*(L*(A1+4*F*gain)-d*(hH**2-h2+L*(PH-PL-c('.12')*s)))
    i2=C1**n*L*(A2+2*gain**2)
    for l,u in [(c(sl),c(sr))]:
     cuts=[[lx,ux],[0,1],[R(yl),R(yr)],[l,u]]
     vals=[exact(P,cuts) for P in (core,)]
     alpha=c('.115') if arm<2 else c(0)
     a0,c0,h0=controls([mix+i1*alpha+i2*alpha**2,i1+2*i2*alpha,i2],[(v[0],v[1]) for v in cuts])
     assert min(vals)>0 and a0>0 and h0
     print(yl,row,arm,*map(float,vals),a0,c0,h0,flush=True)

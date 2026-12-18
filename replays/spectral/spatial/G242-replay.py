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

def basis(A,cuts,slabs):
 deg=tuple(map(max,zip(*(q.degrees() for q in A))))
 factors=[bintrans(n,l,r) for n,(l,r) in zip(deg,cuts)]
 def trans(q):
  r,Q=q.clear_denoms()
  lens=q.degrees()
  V=np.zeros(tuple(k+1 for k in lens),object);r=int(r)
  for ix,v in Q.items():V[ix]=int(v)
  for h in sorted(range(4),key=lambda d:(deg[d]+1)/(lens[d]+1)):
   M,D=factors[h]
   V=np.moveaxis(np.tensordot(M[:,:lens[h]+1],V,axes=(1,h)),0,h)
   r*=D
  V=(V.flatten()*10**11)//r
  assert min(V)>=-10**13 and max(V)<=10**13
  return np.array(V,np.int64)
 B=np.stack([trans(q) for q in A],axis=1)
 assert abs(int(B.max()))<=10**13 and abs(int(B.min()))<=10**13
 ret=[]
 for j1,j2 in slabs:
  Z=sb(j1,j2,arm)
  U=np.abs(B).max(axis=0)
  assert sum(int(u)*(abs(int(v))+1) for u,v in zip(U,np.abs(Z).max(axis=1)))<2**63
  W=B@Z-np.maximum(-B,0).sum(axis=1)[:,None]
  ii,jj=np.unravel_index(W.argmin(),W.shape)
  if W[ii,jj]<0:print('MIN',j1,j2,deg,list(map(int,np.unravel_index(ii,tuple(k+1 for k in deg)))),int(jj),flush=True)
  ret.append(np.min(W))
 return ret
@cache
def sb(j1,j2,arm):
 j=S.Symbol('j');r=(1-j)**2*(1+j*(c('.18')+c('.4')*(1-j)+c('.3')*(1-j)**4))
 m=1-r;o=c('1.12')*j+(c('.014') if j2>0 else 0) if arm==2 else c('1.02')*(j-c('.011')) if j1>=c('.011') else 0
 out=[1,j,j*j,j**3,m,m*m,m*j,m*j*j,m**2*r**3,o,o*j,o*m,o**2]
 P=[S.Poly(t,j) for t in out];ndeg=40
 assert max(p.degree() for p in P)<=ndeg
 T,D=bintrans(ndeg,j1,j2)
 z=[]
 for p in P:
  vec=T@np.array([p.nth(k) for k in range(ndeg+1)],object)
  assert min(vec)>=0
  z.append([int(t*100000/D) for t in vec])
 return np.array(z,np.int64)
i=3
ARM=int(argv[1]);G=json.loads(open(argv[2]).read());n=len(G[0][0][0])-1
T=Tc.from_dict({(j,k,0,m):c(v,10**13) for (j,k,m),v in np.ndenumerate(recover(G,1)) if v})
C1=(1+s)*c('.4')
P=sum(Tc.from_dict({(j,k,0,0):v})*((s-1)*c('.4'))**m*C1**(n-m) for (j,k,_,m),v in T.items())
x=c('.30')+c('.08')*X
v=b*x;d=q+v*s-1;L=1-v*s
dc=x-c('.258198')
xc=(x-c('.2582'))/c('.1218')
tau=xc*(c('1.35')-c('.35')*xc)
ze=c('.68')+c('.03')*tau
z=c('.25')+ze
pm=s*z+B
Df=-c('.07050')-c('.21')*b*b*(1-y)
t=s-c('1.14')
H=(1+s)*(s-1)**2;W=2*q+7*H;wg=c('1.61')+c('2.38')*(q-1)+c('3.80')*H
kw=c('.61')-5*(x-c('.30'))
kk=(1-kw)**2/c('31.46')
xe=c('.31')-c('2.98')*(x-c('.30'))-c('.34')*t
ee=xe+c('.12')*q
wk=c('.13')+c('2.72')*(x-c('.30'))
D0=x*z-b*y
ft=c('1.75')+c('.65')*tau
dE=c('.030')+c('.12')*t
for arm,(sl,sr) in enumerate([('1.14','1.18'),('1.18','1.36'),('1.36','1.55')]):
 zc=s-c('1.18') if arm else Tc.zero
 E=(c('.65')**2-c('.57')**2)/c('1.82') if arm else c(0)
 offset=c('.2079')-A+D-C*ratpow(c('1.015'),c('1.82'),-1)-E*ratpow(c('1.18'),c('1.82'),-1)
 assert offset>0
 PL=Df+offset*tpower(s,c('.18'),1)+(A+C+E)*q-D*tpower(s,-c('1.40'),-1)
 h2=c('.89')**2*tpower(s,-c('1.40'),1)
 f=c('.27')+c('.22')*s+c('.35')*(s-c('1.015'))+c('.08')*zc
 df=c('.39')+c('.67')*s+c('.065')*zc-f
 hH=c('1.28')-c('.35')*s*(1-s/8)
 dh=c('.125')+c('.15')*t
 PH=q*(c('.67')**2+c('.35')**2*(1-s/8))+s*(c('.735')**2-c('.67')**2)*zc
 F=f-c('.515')*pm
 U=c('.027')*zc
 U0=U*(pm*(q-1)+B)
 score=(q-1)*(f*f-e*e)+2*B*e*(f-e)-c('.003')*(1+s)*(s-1+c('.12671')*x)**2+U0
 core=P*L+C1**n*(L*score-d*(h2+L*PL))
 DD=L*C1**n
 A1=DD*2*df*((q-1)*f+B*e)-C1**n*d*(hH**2-h2-dh**2+L*(PH-PL-c('.12')*s))
 A2=DD*(df**2*(q-1)-d*c('.12')*s)-C1**n*d*dh**2
 J1=-DD*(b*s**3*ze*ft*D0+U*s*ze*(q-1))
 J2=DD*(b*s**3*ze**2*(ft*x-3*(1-tau)*D0)-U0)
 J3=-DD*3*b*s**3*ze**3*(1-tau)*x
 for idm,yl,yr,MM in [(0,'.50','.84',c('1.302')),(4,'.50','.805',c('1.302')),(5,'.805','.84',c('1.294')),(1,'.84','.87',c('1.291')-c('.95')*(y-c('.84'))),(2,'.87','.90',c('1.256')-c('1.35')*(y-c('.87'))),(3,'.90','.98614',c('1.207')-c('1.80')*(y-c('.90')))]:
  g0=MM-z*z;g1=2*ze*z;g2=-ze**2
  V0=2*wk*D0-wk**2*g0;V1=-2*wk*x*ze-wk**2*g1;V2=-wk**2*g2
  xc=[(0,c(0),c('.75')),(1,c('.75'),c(1))]
  if idm==3 and arm==1:xc=[(0,c(0),c('.375')),(0,c('.375'),c('.75')),xc[1]]
  for row,lx,ux in xc:
   alpha=c('.559')-c('1.01')*t+c('.162')*t*t+(c('.45')*(c('.38')-x) if row==0 else Tc.zero)
   for mode in (0,1,2):
    if arm!=ARM:continue
    if idm>=4 and not (row==1 and mode==0 and arm==1):continue
    if (arm,idm,row,mode)==(1,0,1,0):continue
    
    T=W if mode==0 else Tc.one if mode==1 else ee
    Dk=kk*W if mode==0 else Tc.zero
    gam=(alpha+c('.04675')*q)*T-(kw**2*q if mode==0 else xe*T)
    S0=(gam*q*V0-Dk*g0)
    if mode:S0-=c('.061')*q*dc**2*T
    if mode==2:S0-=c('.0016')*(q-wg*ee)
    Vq=DD*dE*q*T
    cols=[core*T+DD*S0,J1*T+DD*(gam*q*V1-Dk*g1),J2*T+DD*(gam*q*V2-Dk*g2),J3*T,A1*T-Vq*V0,A2*T,-Vq*V1,-Vq*V2,DD*c('.40')*d*s*T,4*DD*F*T,4*DD*c('.515')*s*ze*T,4*DD*df*T,-2*DD*T]
    slabs=[(c(0),c(0)),(c(0),c('.011')),(c('.011'),c('.1')),(c('.1'),c(1))]
    d0=basis(cols,[(lx,ux),(0,1),(c(yl),c(yr)),(c(sl),c(sr))],slabs)
    print(arm,idm,row,lx,mode,*d0,flush=True)
    assert min(d0)>0

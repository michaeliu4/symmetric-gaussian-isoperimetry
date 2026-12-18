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
T,t,z,x,b,y=ring('t,z,x,b,y',S.QQ)

def grid(X):
 return list(zip(X,X[1:]))
vct=[[0,0,258,342,424,445,456,508,563,563,619,619,677,737,798,921,1013,1317,1593,2305],
     [0,0,373,482,579,606,622,683,747,747,812,812,877,935,990,1113,1220,1558,1867,2632]]
bd=[R(i,1000) for i in (0,700,800,880,950,980,1000,1010,1020,1025,1030,1035,1040,1050,1060,1080,1100,1150,1200,1300,1700)]
@cache
def make(branch,high,mu,eps,keep,ell=0):
 right=branch>=2
 n=1+t if right else t
 d=1-t if right else T.one
 B=b*b*y;a=b*y;v=b*x
 c=(z-R('.15'))/R('.78')
 r=c**2*(1+R('.18')*(1-c))
 def pp(h):
  v=[R(1),2*h]
  for i in range(1,12):v.append((2*h*v[i]+(i-1)*v[i-1])/(i+1))
  return sum(a*t**j for j,a in enumerate(v))
 fL=R('.27')*d+R('.22')*n
 if branch==0:fL+=R('.05')*(1-n/R('.70'))
 if branch==3:fL+=R('.35')*(n-R('1.025')*d)
 if right:
  hL=R('.89')*(pp(R('-.75'))-3*t**13)
  k=R('1.06')*R('.6675')**2/R('1.655')
  j=R('.3314')/R('1.845');l=R('.2765')/R('1.845')
  if branch==2:j-=l;l=0
  p0=(R('.2079')+k-j-l*R('.04661158'))*(pp(R('.155'))-3*t**13)
  p0=p0*d*d-k*(pp(R('-1.5'))+81*t**13)*d*d+j*n*n
 else:
  hL=R('1.28')-R('.155')*n-R('.235')*n*n
  p0=n*n*(R('.128')+R('.010')*n+R('.0699')*n*n)
 h=r*d*d*hL+(1-r)*(R('1.28')*d*d-R('.335')*(n*d-R('.075')*n*n))
 f=r*fL+(1-r)*(R('.32')*d+R('.67')*n)

 pH=R('.4489')*n*n*d+R('.112225')*n*n*(d-R('.075')*n)
 Dlo=R('.08')*(b-x)-R('1.14')*b*b
 Dhi=R('.08')*(R('1.012')*b-x)-R('.90')*b*b
 q=n*n-d*d;de=q+v*n*d
 cost=(Dlo*de*d*d if right else n*n*(Dhi*q+Dlo*v*n))
 w=f-mu*(z*n+B*d)
 base=(f-fL)*(q*(f+fL)*d+R('.975')*B*d**4)
 base+=(2*w*w-(R('.5')*(w-eps*d)**2 if eps else 0))*d**3
 base-=(1-r)*(de*(pH-p0*d)-cost*d)
 base-=R('2.4')*b*n**3*d*d*(R('.93')-z)*(x*z-a)
 if keep:
  base+=d**5*(R('.106')*(B-v*(1-v/2))**2-R('.00000003'))
  if right:
   M=(R('1.32') if high else R('1.315'))*b-R('.079')+(R('.08')*b+R('1.94')*b*b-R('.216'))*b
   lam=R('.025')+R('.23')*(b-R('.10'))
   base+=d**3*(R('.137')*d*d-R('.07344')*de)*(x-R('1.012')*b)**2
   base+=d**2*de*((lam*(v/2-v*v/8)-M*(x-b))*d+ell*(n-d))
 Z=R('1.38')-z*z;E=(x*z-a)**2
 A=(base*(d-v*n)-(h*h-d**4*hL*hL)*de)*n
 return A*Z,(d-v*n)*d**6*E
def power(A):
 n,P=A.clear_denoms();a=np.zeros(tuple(k+1 for k in P.degrees()),dtype=object)
 for j,v in P.items():a[j]=int(v)
 return a,n
def tr(K,i,l,r):
 a,n=K
 if a.shape[i]==1:return K
 M,K=bintrans(a.shape[i]-1,l,r)
 a=np.moveaxis(np.tensordot(M,a,axes=(1,i)),0,i)
 return a,n*K
def lin(X,Y,c):
 a,m=X
 b,n=Y

 # pad power first dimension, elevate degree for others
 for i in range(1,5):
  if a.shape[i]<b.shape[i] and i!=1:a,m=up(a,m,i,b.shape[i]-1)
  if b.shape[i]<a.shape[i] and i!=1:
   b,n=up(b,n,i,a.shape[i]-1)
 assert b.shape[1]<=a.shape[1]
 g=lcm(m,n);out=a*((g//m)*10000)
 sl=tuple(slice(0,j) for j in b.shape)
 out[sl]+=b*((g//n)*c)
 return out,g*10000
def up(a,n,i,N):
 k=a.shape[i]-1
 H=lcm(*(comb(N,j) for j in range(N+1)))
 M=np.array([[comb(k,m)*comb(N-k,j-m)*(H//comb(N,j)) if m<=j<=N-k+m else 0 for m in range(k+1)] for j in range(N+1)],object)
 return np.moveaxis(np.tensordot(M,a,axes=(1,i)),0,i),H*n

def step(b,lo,hi,A,pr=False):
 if b>=2:lo=(lo-1)/(lo+1);hi=(hi-1)/(hi+1)
 # reduce z before or after?
 if b==0:
  assert not A[0][0].any(); A=A[0][1:],A[1]
 P=tr(A,0,lo,hi)
 if P[0].shape[1]==1:return float(P[0].min()/P[1])
 def zr(l,r,d):
  B,m=tr(P,1,l,r)
  mn=B.min()
  if mn>0 or d==0:return float(mn/m)
  return min(zr(l,(l+r)/2,d-1),zr((l+r)/2,r,d-1))
 return zr(R('.25'),R('.93'),7)

@cache
def pk(br,j,mu,eps,keep,m):
 A,G=make(br,j,mu,eps,keep,m)
 def prep(a):
  l,h=(R('.18'),R('.20')) if j else (R('.152'),R('.18'))
  return tr(tr(tr(power(a),4,ya,yb),3,R('.10'),R('.15')),2,l,h)
 return prep(A),prep(G)
def proof(st,ed):
 for j in [0,1]:
  out=[]
  for i,(ll,rr) in enumerate(grid(bd)):
   if i<st or i>=ed:continue
   br=0 if i==0 else 1 if rr<=1 else 2 if rr<=R('1.025') else 3
   near=ll>=R('.98') and rr<=R('1.2')
   eps=R('.007') if ll>=R('.98') and rr<=R('1.15') else 0
   m=0
   if br>=2 and near:m=R('.058' if j==0 and i<=8 else '.051' if j==0 and i<=10 else '.042' if i<=15 else '.037' if i==16 else '.031')
   A,G=pk(br,j,mu,eps,near,m)
   M=lin(A,G,vct[j][i]);c=step(br,ll,rr,M)
   out.append(c)
  print(st,ed,ya,j,'%.8g'%min(out),flush=True)
  assert min(out)>0
def run():
 global ya,yb,mu
 ya,yb,mu=R('.5'),R(1),R('.51758')
 proof(0,4);proof(19,20)
 for a,b0,h in [(50,80,51758),(80,90,51530),(90,100,50801)]:
  pk.cache_clear();make.cache_clear()
  ya,yb,mu=R(a,100),R(b0,100),R(h,10**5)
  proof(4,5);proof(18,19)
 for a,b0,h in [(50,78,51758),(78,80,51676),(80,83,51530),(83,86,51317),(86,90,51092),(90,100,50801)]:
  pk.cache_clear();make.cache_clear()
  ya,yb,mu=R(a,100),R(b0,100),R(h,10**5)
  proof(5,18)
run()
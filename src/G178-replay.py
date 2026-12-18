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

from functools import lru_cache
from math import factorial
T,t,x,b,y,z,r,h=ring('t x b y z r h',S.QQ)
def D(C,E,err):
 w=R('.001375')*y**3-R('.016775')*y**2+R('.1617')*y*C+R('.040425')*y+C*C/8+2*C*E-R(12523,3200)*C+E-R(99673,64000)
 return b**6*w+b**4*(-R('.00935')*y*y+R('.1617')*y-R('1.01415')*C+E-R(12923,6400))+b**3*C/10+b**2*(R('.2156')*y-R('1.13915'))+b/10-R('.022')+err
@cache
def carrier(right,sg):
 A=recover(G176[sg],right)
 return sum((R(int(v),10**13)*((x-R('.15'))/R('.23'))**i*(20*b-3)**j*t**k) for (i,j,k),v in np.ndenumerate(A) if v)
def make(br):
 right=br>=2
 n=1+t if right else t
 d=1-t if right else T.one
 X=(x-R('.22'))/R('.16');tau=X*(1+R('.35')*(1-X))
 z0=R('.93')+R('.03')*tau
 Z=R('.20')+z*(z0-R('.20'));v=x*b;a=b*y;B=b*b*y
 dz=z0-Z
 Fdisp=dz*(R('2.4')*tau+(1-tau)*(R('1.75')+3*dz))
 # F uses Z=.20+beta(z_0-.20), no z above z_0
 def pp(l):
  cs=[R(1),2*l]
  for i in range(1,20):cs.append((2*l*cs[i]+(i-1)*cs[i-1])/(i+1))
  return sum(a*t**i for i,a in enumerate(cs))
 fl=R('.27')*d+R('.22')*n
 if not br:fl+=R('.075')*(1-n/R('.7'))
 if br>=3:fl+=R('.35')*(n-R('1.015')*d)
 if br>=4:fl+=R('.08')*(n-R('1.18')*d)
 if right:
  hl=R('.89')*(pp(R('-.70'))+4*t**21)
  I=R('1.06')*R('.623')**2/R('1.58')
  C=R('.2079')+I-R('.0549')/R('1.82')
  j=R('.0549')/R('1.82')
  for gate,u,fac,w in [(3,'1.015','1.02746774','.2765'),(4,'1.18','1.35152864','.0976')]:
   assert R(fac)**50<R(u)**91
   if br>=gate:
    C-=R(w)*R(fac)/R('1.82')
    j+=R(w)/R('1.82')
  assert C>0
  pl=d*d*(C*(pp(R('.18'))+4*t**21)-I*(pp(R('-1.4'))-160*t**21))+j*n*n
 else:
  hl=R('1.28')-R('.155')*n-R('.235')*n*n
  pl=n*n*(R('.128')+R('.010')*n+R('.0699')*n*n+R('.034')*n*(n-1))
 hh=R('1.28')*d*d-R('.32')*n*(d-n/10);fh=R('.345')*d+R('.735')*n
 ph=n*n*(R('.735')**2*d+R('.32')**2*(d-n/10))
 f=r*fl+(1-r)*fh
 H=r*d*d*hl+(1-r)*hh
 pp=r*pl*d+(1-r)*ph-h*n*d*(d if right else n)
 q=n*n-d*d;de=q+v*n*d;div=d-v*n
 # clear by n*d^5*(d-v*n) (divide first by n on short branch)
 base=-de*pp
 base+=q*d*(f*f-R('.2401')*d*d)
 base+=d**4*R('.98')*B*(f-R('.49')*d)
 expc=R('.01485') if right else R('.0152')
 base+=d**3*q*(R('.1078')*B+expc*B**2)
 base+=2*d**4*B*((R('.1078')*B+R('.01485')*B**2)*d-(R('.11')*B+R('.0281')*B**2)*f)
 base-=b*n**3*d*d*Fdisp*(x*Z-a)
 base-=R('.135')*d**5*(x-b-R('.082')*b**3)**2
 base-=R('.003')*(n+d)*d*d*((n-d+v*d/2)**2+(T.zero if right else (d-n)*v*v/4))
 if right:base-=R('.02')*d*(n-d)**4
 mult=n*div
 ps=de*d**3 if right else de*n*n
 base-=R('.000001')*(q if right else -q)*(n*d*(d if right else n))+R('.000001')*v*n*d*(n*d*(d if right else n))
 A=[base*mult-n*H*H*de]
 # D- split into x-free and additive slope, base in A[0]
 A.append(mult*ps*r*R('.08')*(x-R('.22')))
 A.append(mult*ps*r*R('.0064'))
 for sg,E in enumerate([R('.014'),-R('.155')]):
  DD=D(R('.082'),E,R('.000013'))
  A.append(mult*(carrier(int(right),sg)*d**5-ps*r*DD))
  if not right:
   DL=D(R('.516'),R('.014'),-R('.000013'))-R('.019')*b*b
   A.append(mult*(carrier(int(right),sg)*d**5-ps*r*DL))
 # square positive branch and clip
 U=Z*n+B*d;u0=z0*n+B*d
 m=R('.5137')
 a1=f-m*U; a2=fl-m*u0
 A.append(mult*2*d**3*(a1*a1-a2*a2))
 A.append(mult*4*d**3*((a1-a2)*U))
 A.append(mult*2*d**3*(a2*a2))
 # Angular lower gamma=(c0+c1 r) times V0 or Vhi; already enabled
 G=d**6*div
 A.extend([G*(x*Z-a)**2,G*(x*Z-a)**2*r,G*x,G*x*x,G*x*r,G*x*x*r])
 if br==0:
  for i in range(len(A)-6):A[i]=A[i].exquo(n)
 assert all(v<=h0 for P in A for v,h0 in zip(P.degrees(),[49,10,8,3,3,2,1]))
 return A

from collections import defaultdict
K=2**36
def src(A):
 E=[5,-2327,23772903,-647586,40933508,-709518200,4147659084,-16518676837,46115029859,-90841740475,125656172832,-119340885280,73940961788,-26804323414,4291264141]
 RR=z*z*(1+(R('.18')+R('.40')*z+R('.30')*z**4)*(1-z))
 H=sum(w*z**j for j,w in enumerate(E))/10**8
 T1=H-RR*(1-RR)*(1-R('.4')*RR**5)/5
 D,Q=T1.clear_denoms()
 mat,mm=bintrans(49,0,1)
 assert max(abs(mat@np.array([int(Q.get((0,0,0,0,i,0,0),0)) for i in range(50)],object)))*10**6<mm*D
 # ax order t,x,b,y,z
 keys=defaultdict(dict)
 for j,U in enumerate(A):
  for m,v in U.items():keys[(j,m[4:])][m[:4]]=v
 N=max(p.degrees()[0] for p in A)
 frames=defaultdict(list)
 M,h=bintrans(14,0,1)
 for (j,(p,q,l)),vals in keys.items():
  a=z**p*RR**q*H**l
  assert a.degrees()[4]<=14
  cp,ap=a.clear_denoms()
  vec=M@np.array([int(ap.get((0,0,0,0,i,0,0),0)) for i in range(15)],object)
  iM=tuple(int(u*K//(h*cp)) for u in vec)
  n0,pp=T.from_dict({k+(0,0,0):v for k,v in vals.items()}).clear_denoms()
  D=np.max(list(vals),axis=0)+1
  X=np.zeros(tuple(D),dtype=object)
  for k,v in pp.items():X[k[:4]]=int(v)
  frames[j].append((X,int(n0),iM))
 return N,frames
def exactbound(N,frames,v0,v1,X0=R('.22'),X1=R('.38')):
 # exact x,b,y,t on master intervals, local native y and b? common soon.
 mats=[]
 for n,lr in zip((N,10,8,3),[(v0,v1),(X0,X1),(R('.15'),R('.199232')),(R('.5'),1)]):
  mats.append(bintrans(n,*lr))
 out={}
 for j,groups in frames.items():
  rank=[]
  for X,n,V in groups:
   for l in sorted(range(4),key=lambda i:X.shape[i]/mats[i][0].shape[0],reverse=True):
    if X.shape[l]==1:continue
    P,h=mats[l]
    X=np.moveaxis(np.tensordot(P[:,:X.shape[l]],X,axes=(1,l)),0,l)
    n*=h
   u=(X*K)//n
   assert np.max(np.abs(u))<=4*K and max(map(abs,V))<=K
   C=np.array(u,dtype=np.int64)
   rank.append((np.array(V,dtype=np.int64),C))
  out[j]=rank
 return out

def prod(A,B):
 # 2^36 scaling; exact floor modulo the last 1 bit
 a=A>>18;b=B>>18
 c=A-(a<<18);d=B-(b<<18)
 return a*b+((a*d+b*c+((c*d)>>18))>>18)
@cache
def operator(n,l,u):
 assert 0<=l<=u<=1
 if l==0 and u==1:return None
 M,Q=bintrans(n,l,u)
 D=64*K
 B=(M@berncoef(n))*D//Q
 assert B.min()>=0 and B.sum(axis=1).max()<=D
 return np.array(B,dtype=np.int64)
def split(A,i,l,u):
 if A.shape[i]==1 or l==0 and u==1:return A
 v=operator(A.shape[i]-1,l,u)
 c=np.moveaxis(A,i,-1)
 a=c>>20;b=c-(a<<20)
 return np.moveaxis(((a@v.T+((b@v.T)>>20))>>22),-1,i)
def restr(out,i,l,u):
 return {j:[(V,split(C,i,l,u)) for V,C in A] for j,A in out.items()}
def mat(A):
 return sum(prod(V,C[...,None]) for V,C in A)
def fix(a,Q=2**20):
 return int(S.floor(a*Q))
def refine(A,c):
 return prod(A,fix(c,K))
def xx(out,br,j,c0,c1,p,add=False):
 # Y spaces
 d=len(out)-9
 B0=mat(out[0])+mat(out[1+(j>=5)])
 B=np.minimum.reduce([mat(out[j]) for j in range(3,d)])
 B0=B0+B+mat(out[d])
 Delta=mat(out[d+1])
 if add:B0=B0+mat(out[d+2])
 num=refine(mat(out[d+3]),c0)+refine(mat(out[d+4]),c1)
 alt=refine(refine(mat(out[d+5]),p)-mat(out[d+6]),c0)+refine(refine(mat(out[d+7]),p)-mat(out[d+8]),c1)
 assert all(np.abs(Q).max()<=4*K for Q in (B0,Delta,num,alt))
 return (B0,Delta,num,alt)
Mlist=[5137,5123,5115,5107,5098,5089,5078,5068,5058,5047,5035,5024,5013,5002,4990,4983,4976]
@cache
def rate(Y):
 i=max(0,min(len(Mlist)-1,int(Y*100)-83))
 return R(5137-Mlist[i],10000)
@cache
def cap(y):
 m=min(R('1.323'),R('1.290')-R('.88')*(y-R('.84')),R('1.213')-R('1.78')*(y-R('.90')),R('1.105')-R('2.30')*(y-R('.95')),R('1.031')-R('2.65')*(y-R('.98')))
 if y>=R('.79'):
  e=1-y-R('.118')*R('.0225')
  m=min(m,1-y*R('.0225')+e*(R('3.455')-11*y*e))
 return max(R('.96'),m)
def z00(x):
 t=(x-R('.22'))/R('.16')
 return R('.93')+R('.03')*t*(1+R('.35')*(1-t))
def u0(x,b):
 return R('.20')+b*(z00(x)-R('.20'))

# Input G177 coefficient table
G177=[list(map(int,row.split())) for row in """230 574 1126 1219 1446 1597 1870 2587 3741 4941 6169 6735 7286 7824 8335 8792 9227 9602 9928 10195 10391 10495 10350 10120 9831 9484 9076 8606 8071 7471 6804 6067
240 585 1142 1235 1458 1605 1876 2587 3729 4915 6120 6675 7217 7747 8221 8666 9066 9405 9690 9900 10014 9861 9646 9374 9041 8648 8191 7670 7082 6426 5699 4900
260 606 1775 1955 2338 2604 2909 3692 4915 6159 7361 7925 8478 8968 9433 9825 10171 10428 10587 10492 10329 10107 9825 9460 9015 8501 7917 7260 6528 5718 4829 3857
280 626 1807 1985 2360 2617 2916 3684 4876 6077 7233 7779 8270 8730 9111 9425 9643 9654 9540 9366 9133 8813 8419 7956 7421 6814 6131 5369 4527 3602 2591 1492
300 644 1839 2015 2380 2628 2918 3669 4827 5972 7088 7582 8035 8412 8707 8845 8805 8687 8509 8270 7944 7546 7078 6537 5922 5228 4455 3599 2657 1626 -333 -2506
320 661 2494 2755 3274 3630 3952 4765 5986 7155 8283 8762 9163 9457 9557 9560 9461 9301 9077 8789 8412 7961 7435 6833 6152 5388 4539 3601 2572 1404 -128 -1807
340 677 2524 2781 3286 3627 3941 4732 5911 7017 8064 8468 8743 8819 8830 8735 8579 8360 8075 7721 7297 6799 6212 5540 4786 3945 3015 1908 487 -1083 -2781 -4611
350 685 2564 2817 3311 3638 3944 4715 5876 6976 7976 8300 8512 8574 8545 8434 8260 8023 7720 7347 6902 6383 5787 5111 4301 3291 2179 832 -678 -2315 -4084 -5989
360 693 2827 3113 3665 4031 4338 5103 6251 7322 8240 8481 8647 8686 8613 8478 8280 8017 7687 7286 6813 6263 5635 4892 3934 2875 1607 159 -1423 -3986 -6738 -9686
370 700 2840 3124 3667 4022 4324 5075 6203 7240 8031 8245 8363 8363 8268 8112 7893 7608 7254 6830 6331 5754 5086 4183 3180 1985 -134 -2426 -4896 -7551 -10400 -13449
380 708 2853 3133 3665 4012 4309 5045 6146 7153 7804 7995 8074 8032 7914 7735 7492 7182 6803 6351 5823 5217 4389 3441 2364 1048 -392 -1960 -3661 -5696 -7900 -10267""".splitlines()]
cuts=[84,88,95,100,103,110,120,130,140,145,150,155,160,165,170,175,180,185,190,195,200,205,210,215,220,225,230,235,240,245,250]
cuts=[R(k,100) for k in cuts]
def angular(j,L,U):
 X,p=[R(c,1000) for c in G177[j][:2]]
 if L<R('.84'):return R(0),R(0),p
 i=max(i for i,m in enumerate(cuts) if m<=L)
 assert U<=cuts[i+1]
 c=R(G177[j][2+i],10000)
 if j>=8 and L>=1:
  t=R('.70')*(1-L**-2)
  c+=R('.06')*sum(t**i/factorial(i) for i in range(6))
 h=(R('1.28')-R('.32')*U*(1-U/10))**2
 if U<=1:l=(R('1.28')-R('.155')*U-R('.235')*U**2)**2
 else:
  d=int(10**8*float(U)**(-1.4))+1
  while R(d,10**8)**5*U**7<1:d+=1
  while R(d-1,10**8)**5*U**7>=1:d-=1
  l=R('.7921')*R(d,10**8)
 bs=R('.199232')
 price=bs**2*U**5/((1-bs*U*X)**2*(1-bs*U*p))
 return c-price*h,price*(h-l),p
def mainco(t,eps):
 return t if eps else (t-1)/(t+1)
def asrow(X):
 return np.broadcast_arrays(*X)
def combine(A,i,j):
 out=np.minimum(refine(A,i),refine(A,j)) if i!=j else refine(A,i)
 return out
def rec(arr,y0,y1,B0,B1,x0,dep=0,ind=None,upper=False,clipped=False,debug=False):
 global success,deep,calls
 y0=R(y0);y1=R(y1);B0=R(B0);B1=R(B1)
 P,D,A,G=arr
 c0=cap(y0)-u0(x0,B0)**2
 c1=cap(y1)-u0(x0,B1)**2
 assert 0<c1<=c0 and 1/c1<27
 # monotone cap jump: min V132 vs T157b
 if clipped:H=np.minimum(0,G)
 else:H=np.minimum(combine(A,1/c0,1/c1),G)
 rates=(rate(y0),rate(y1))
 if upper:rates=(R(0),R(0))
 allowed=P+combine(D,*rates)+H
 calls+=1;deep=max(dep,deep)
 if allowed.min()>guard:return allowed.min()
 if dep>=22 or (y1-y0<=R('.001') and B1-B0<=R('.0001')):
  k=np.unravel_index(np.argmin(allowed),allowed.shape)
  print('fail',float(y0),float(y1),float(B0),float(B1),k,tuple(j[k]/K for j in arr),float(allowed.min()/K),flush=True)
  return allowed.min()
 # prune t,x,b slices
 bad=(allowed.min(axis=(-1,-2))<=guard)
 A0=tuple(a[bad] for a in arr)
 if debug:print('level',dep,bad.sum(),float(y0),float(y1),float(B0),float(B1),float(allowed.min()/K))
 leftZ=B1-B0>R('1/16') or (B1-B0>0 and B1-B0>R('.54')*(y1-y0))
 if leftZ:p,q,i=B0,B1,-1
 else:p,q,i=y0,y1,-2
 m=(p+q)/2
 if not leftZ:
  # interval boundaries selected for parameter jumps
  for a in [79,84,94,90,97,96,95,93,92,91,89,88,87,86,85,98,99,80,81,82,83]:
   if p<R(a,100)<q:m=R(a,100);break
 mm=2**62
 for s0,s1 in [(p,m),(m,q)]:
  I=tuple(split(V,i,(s0-p)/(q-p),(s1-p)/(q-p)) for V in A0)
  val=rec(I,y0 if leftZ else s0,y1 if leftZ else s1,s0 if leftZ else B0,s1 if leftZ else B1,x0,dep+1,ind=None,upper=upper,clipped=clipped)
  if val<=guard:return val
  mm=min(mm,val)
 return min(mm,guard+1 if np.all(allowed<=guard) else allowed[allowed>guard].min())
guard=30000
def step(out,j,br,L,U,x0,debug=False):
 global success,deep,calls
 c0,c1,p=angular(j,L,U)
 assert abs(c0)+c1<8 and c1>=0
 add=L>=R('1.30') or U<=R('.84')
 # full square credit where exact sign; clipped z>=z0 retains none.
 V=list(asrow(xx(out,br,j,c0,c1,p,add)))
 if c0+c1<=0:V[2]=np.zeros_like(V[2])
 mm=rec(V,R('.5'),1,0,1,x0,debug=debug)
 if mm<=guard:return mm
 if L>=R('.84'):
  Z=tuple(a[...,0:1] for a in V)
  mm=min(mm,rec(Z,R('.5'),1,0,0,x0,clipped=True))
 if add:
  Z=tuple(a[...,14:15] for a in V)
  Z=(Z[0]-mat(out[len(out)-7])[...,14:15],*Z[1:])
  mm=min(mm,rec(Z,R('.5'),1,1,1,x0,upper=True))
 return mm
def cert(branches=(0,1,2,3,4),rows=range(11),lo=0,hi=3,debug=False):
 global calls,deep
 for br in branches:
  c=[R(0),R('.7'),R(1),R('1.015'),R('1.18'),R('2.5')];a,b=c[br:br+2]
  f=lambda v:mainco(v,br<2)
  l=f(a);u=f(b)
  N,frames=src(make(br))
  M=exactbound(N,frames,l,u)
  ss=sorted({a,b}|{r for r in cuts if a<r<b}|{j for j in [R('1.015'),R('1.18')] if a<j<b})
  for j in rows:
   L=R(G177[j-1][0] if j else 220,1000);U=R(G177[j][0],1000)
   sub=restr(M,1,(L-R('.22'))/R('.16'),(U-R('.22'))/R('.16'))
   v=[]
   calls=0;deep=0
   s1=sorted(set(ss+([R('1.525'),R('1.575'),R('1.625'),R('1.675'),R('1.725')] if j>=9 and br==4 else [])))
   for H,W in zip(s1,s1[1:]):
    if lo>H or hi<=H:continue
    P=restr(sub,0,(f(H)-l)/(u-l),(f(W)-l)/(u-l))
    mm=step(P,j,br,H,W,L,debug)
    if mm<=guard:print('ERROR',br,j,H,W,flush=True)
    v.append(mm)
   assert min(v)>guard and deep<=22
   print('result',br,j,min(v),deep,calls,flush=True)

def Dtcheck():
 D0,b,Y,C,E=ring("b Y C E",S.QQ)
 u=b+C*b**3
 dc=R('.125')+E*b*b
 q=u*b;B=Y*b*b
 s=1-q/2+q*q/8;w=s+q
 e=R('.49');f=e-R('.11')*B-R('.0275')*B**2-R('.01375')*B**3
 j=R('.27')+R('.22')*s
 h=R('1.28')-R('.155')*s-R('.235')*s*s
 p=s*s*(R('.128')+R('.010')*s+R('.0699')*s*s+R('.034')*s*(s-1))
 delta=1+j*j-e*e-h*h-p
 eps=e*e-f*f+(R('.44')*B*f-q*(R('.44')*s*j+j*j-f*f))*(R('1/2')-q*q/16)
 P=(dc*u*u+delta+eps-q*h*h*w)*(1+q*w)+u/10-R('.022')
 bound=sum(R(abs(v))*R('.2')**i*R('.516')**k*R('.156')**l for (i,j,k,l),v in P.items() if i>6)
 assert bound<R('.000011')
 print('coefficient tail:',float(bound))
 for c,w in [(R('.082'),R('.014')),(R('.082'),-R('.155')),(R('.516'),R('.014'))]:
  A=P.subs(C,c).subs(E,w)
  high={(i,j):v for (i,j,k,l),v in A.items() if i<=6}
  T0={(i,j):v for (_,_,i,j,_,_,_),v in D(c,w,0).items()}
  assert high==T0
Dtcheck()

import sys
G176=json.load(open(sys.argv[1]))
cert()

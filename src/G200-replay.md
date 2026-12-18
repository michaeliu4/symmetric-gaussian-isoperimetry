from math import isqrt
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
 return b**6*w+b**4*(-R('.00935')*y*y+R('.1617')*y-R('1.01415')*C+E-R(12923,6400))+b**3*C*R('.08')+b**2*(R('.2156')*y-R('1.13915'))+b*R('.08')-R('.02')+err
@cache
def carrier(right,sg):
 A=recover(G186[sg],right)
 return sum((R(int(v),10**13)*((x-R('.25'))/R('.13'))**i*((b-R('.22'))/R('.03'))**j*t**k) for (i,j,k),v in np.ndenumerate(A) if v)
def make(br):
 right=br>=2
 n=1+t if right else t
 d=1-t if right else T.one
 X=(x-R('.25'))/R('.13');tau=X*(1+R('.35')*(1-X))
 z0=R('.93')+R('.03')*tau
 Z=R('.25')+z*(z0-R('.25'));v=x*b;a=b*y;B=b*b*y
 dz=z0-Z
 Fdisp=dz*(R('2.4')*tau+(1-tau)*(R('1.75')+3*dz))
 # F uses Z=.25+beta(z_0-.25), no z above z_0
 def pp(l):
  cs=[R(1),2*l]
  for i in range(1,20):cs.append((2*l*cs[i]+(i-1)*cs[i-1])/(i+1))
  return sum(a*t**i for i,a in enumerate(cs))
 fl=R('.27')*d+R('.22')*n
 if not br:fl+=R('.12')*(1-n/R('.7'))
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
 hh=R('1.28')*d*d-R('.35')*n*(d-R('.125')*n);fh=R('.39')*d+R('.67')*n
 ph=n*n*(R('.67')**2*d+R('.35')**2*(d-R('.125')*n))
 if br>=4:fh+=R('.065')*(n-R('1.18')*d);ph+=(R('.735')**2-R('.67')**2)*n*d*(n-R('1.18')*d)
 f=r*fl+(1-r)*fh
 H=r*d*d*hl+(1-r)*hh
 pp=r*pl*d+(1-r)*ph-h*n*d*(d if right else n)
 q=n*n-d*d;de=q+v*n*d;div=d-v*n
 # clear by n*d^5*(d-v*n) (divide first by n on short branch)
 base=-de*pp
 base+=q*d*(f*f-R('.2401')*d*d)
 base+=d**4*R('.98')*B*(f-R('.49')*d)
 expc=R('.01485') if right else R('.015334')
 base+=d**3*q*(R('.1078')*B+expc*B**2)
 base+=2*d**4*B*((R('.1078')*B+R('.01485')*B**2)*d-(R('.11')*B+R('.028395')*B**2)*f)
 base-=b*n**3*d*d*Fdisp*(x*Z-a)

 base-=R('.003')*(n+d)*d*d*((n-d+v*d/2)**2+(T.zero if right else (d-n)*v*v/4))

 mult=n*div
 ps=de*d**3 if right else de*n*n
 base-=R('.000001')*(q if right else -q)*(n*d*(d if right else n))+R('.000001')*v*n*d*(n*d*(d if right else n))
 A=[base*mult-n*H*H*de]
 # D- split into x-free and additive slope, base in A[0]
 A.append(mult*ps*r*R('.035')*(x-R('.25')))
 A.append(mult*ps*r*R('.00175'))
 A.append(mult*d**3*n*n*(x-b-R('.285')*b**3)**2)
 for sg,E in enumerate([R('.002'),-R('.171')]):
  DD=D(R('.285'),E,R('.000080'))
  A.append(mult*(carrier(int(right),sg)*d**5-ps*r*DD))
  if not right:
   DL=D(R('.524'),E-R('.028'),-R('.000080'))
   A.append(mult*(carrier(int(right),sg)*d**5-ps*r*DL))
 # square positive branch and clip
 U=Z*n+B*d;u0=z0*n+B*d
 if br>=4:A[0]+=mult*R('.2156')*B*d**3*(U-d)**2
 m=R('.5123')
 a1=f-m*U; a2=fl-m*u0
 A.append(mult*2*d**4*a1)
 if br>=4:A.append(mult*R('.027')*d*(U*q+B*d**3)*((n-R('1.18')*d) if br==4 else R('.37')*d))
 else:A.append(n)
 A.append(mult*2*d**5)
 # Angular lower gamma=(c0+c1 r) times V0 or Vhi; already enabled
 G=d**6*div
 A.extend([G*(x*Z-a)**2,G*(x*Z-a)**2*r,G*x,G*x*x,G*x*r,G*x*x*r])
 if br==0:
  for i in range(len(A)-6):A[i]=A[i].exquo(n)
 assert all(v<=h0 for P in A for v,h0 in zip(P.degrees(),[49,10,8,3,3,2,1]))
 A.append(G)
 A.append((mult if br else mult.exquo(n))*2*d**3*a1*a1)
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
def exactbound(N,frames,v0,v1,X0=R('.25'),X1=R('.38')):
 # exact x,b,y,t on master intervals, local native y and b? common soon.
 mats=[]
 for n,lr in zip((N,10,8,3),[(v0,v1),(X0,X1),(R('.22'),R('.246')),(R('.5'),1)]):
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
def xx(out,br,j,c0,c1,p,add=False,cut=0,lambda0=0):
 # Y spaces
 d=len(out)-11
 B0=mat(out[0])+mat(out[1+cut])
 B=np.minimum.reduce([mat(out[j]) for j in range(4,d)])
 B0=B0+B-refine(mat(out[3]),lambda0)
 Delta=mat(out[d+1]) if br>=4 else np.zeros_like(B0)
 T1=mat(out[d]);Q=mat(out[d+2])
 num=refine(mat(out[d+3]),c0)+refine(mat(out[d+4]),c1)
 alt=refine(refine(mat(out[d+5]),p)-mat(out[d+6]),c0)+refine(refine(mat(out[d+7]),p)-mat(out[d+8]),c1)
 assert all(np.abs(Q).max()<=4*K for Q in (B0,Delta,num,alt))
 return (B0,Delta,num,alt,T1,Q)
@cache
def cap(y):
 m=min(R('1.330'),R("1.318")-R("1.45")*(y-R(".85")),R("1.230")-R("2.18")*(y-R(".90")),R("1.105")-R("2.95")*(y-R(".95")))
 for l,s,g in [(780,1325,28),(805,1315,49),(840,1291,95),(870,1256,135),(900,1207,180)]:
  if y>=R(l,1000):m=min(m,R(s,1000)-R(g,100)*(min(y,R(935,1000))-R(l,1000)))
 return max(R(".96"),m)
def z00(x):
 t=(x-R('.25'))/R('.13')
 return R('.93')+R('.03')*t*(1+R('.35')*(1-t))
def u0(x,b):
 return R('.25')+b*(z00(x)-R('.25'))

# Input G187 coefficient table
G187=[list(map(int,row.split())) for row in """260 587 2877 3883 3869 4967 4986 5642 5607 6787 6807 7488 7496 7666 7658 8166 8162 8674 8667 9347 9301 10975 10979 12543 12532 13948 13925 15062 15037 15752 15724 15807 15781 15460 15435 14767 14742 13706 13683 12256 12235 10392 10372 7863 7827 4508 3874 -718
270 598 2894 3901 3886 4982 5001 5656 5621 6795 6815 7491 7498 7667 7659 8161 8158 8665 8658 9331 9287 10942 10945 12480 12468 13837 13812 14874 14847 15386 15355 15307 15280 14877 14851 14093 14068 12931 12908 11369 11347 9380 8439 5192 4216 92 -772 -5811
280 609 2910 3919 3904 4998 5017 5669 5635 6801 6821 7491 7498 7666 7659 8154 8151 8653 8647 9313 9269 10905 10907 12413 12397 13721 13695 14656 14628 14974 14946 14806 14779 14295 14268 13419 13394 12157 12133 10483 10461 8190 8158 5083 5055 1264 1219 -3609
290 619 2927 3936 3922 5013 5032 5681 5648 6807 6827 7491 7498 7664 7657 8145 8143 8640 8633 9292 9249 10864 10865 12341 12321 13584 13558 14407 14377 14559 14530 14321 14293 13734 13707 12775 12750 11421 11397 9643 9621 7031 7002 3778 3753 -490 -528 -5562
300 629 2944 3954 3939 5028 5047 5693 5660 6812 6831 7489 7496 7660 7653 8135 8132 8624 8618 9269 9227 10820 10815 12263 12241 13434 13407 14105 14073 14145 14116 13838 13810 13176 13149 12134 12109 10688 10664 8708 8678 5887 5861 2325 2286 -2206 -2240 -7476
310 639 2962 3971 3957 5043 5061 5704 5672 6815 6833 7485 7492 7655 7648 8122 8120 8606 8600 9243 9202 10768 10762 12168 12152 13277 13248 13767 13737 13733 13704 13358 13330 12621 12594 11496 11471 9958 9934 7708 7681 4757 4644 432 -733 -6008 -7036 -13422
320 648 2980 3989 3975 5057 5075 5715 5683 6817 6835 7480 7487 7648 7642 8108 8105 8585 8580 9214 9174 10711 10702 12068 12049 13077 13061 13426 13397 13334 13305 12897 12869 12092 12065 10892 10868 9271 9242 6758 5492 1887 764 -3853 -4840 -10516 -11386 -18174
330 657 2998 4006 3992 5071 5089 5725 5694 6817 6835 7473 7481 7640 7633 8091 8089 8563 8557 9183 9143 10650 10638 11964 11941 12847 12844 13088 13059 12939 12910 12440 12412 11567 11541 10293 10269 8442 8416 5817 5796 2311 2280 -1994 -2020 -7220 -7264 -13738
340 666 3016 4024 4010 5084 5102 5734 5704 6816 6834 7465 7472 7630 7623 8072 8071 8538 8533 9149 9109 10586 10571 11841 11830 12614 12586 12752 12724 12546 12518 11986 11959 11046 11021 9698 9674 7621 7598 4839 4806 1089 1061 -3368 -3391 -9045 -9082 -15713
350 674 3034 4041 4027 5097 5115 5742 5713 6813 6831 7455 7463 7618 7612 8052 8050 8511 8506 9113 9072 10518 10500 11691 11683 12351 12323 12428 12400 12171 12143 11555 11529 10555 10530 9120 9098 6839 6818 3813 3784 -68 -93 -4810 -4849 -10756 -10789 -17621
360 682 3052 4058 4045 5109 5127 5750 5721 6809 6827 7444 7451 7604 7598 8029 8027 8481 8476 9074 9033 10447 10425 11503 11495 12077 12050 12107 12080 11798 11772 11128 11103 10069 10045 8440 8421 6063 6044 2800 2774 -1212 -1234 -6316 -6350 -12437 -12466 -19507
370 690 3071 4074 4062 5120 5139 5757 5729 6804 6822 7430 7437 7589 7583 8003 8002 8449 8445 9032 8991 10370 10347 11312 11304 11806 11780 11788 11762 11430 11405 10706 10682 9587 9564 7765 7748 5246 5217 1800 1776 -2389 -2424 -7793 -7963 -15124 -16001 -24485
380 698 3089 4091 4078 5131 5150 5762 5735 6797 6815 7415 7422 7571 7565 7976 7975 8414 8410 8988 8946 10281 10266 11119 11110 11538 11512 11473 11448 11065 11041 10288 10264 9110 9088 7094 7078 4371 4003 74 -1111 -6173 -7206 -13457 -14360 -21866 -22657 -31492""".splitlines()]
cuts=[70,77,84,88,95,99,100,103,106,110,120,130,140,150,160,170,180,190,200,210,220,230,240,250]
cuts=[R(k,100) for k in cuts]
def angular(j,L,U):
 X,p=[R(c,1000) for c in G187[j][:2]]
 if L<R('.77'):return R(0),R(0),p
 i=max(i for i,m in enumerate(cuts) if m<=L)
 assert U<=cuts[i+1]
 p0=R(G187[j][2+2*i],10000);p1=R(G187[j][3+2*i],10000)
 c=min(p0+(p1-p0)*(1/a-1/cuts[i])/(1/cuts[i+1]-1/cuts[i]) for a in (L,U))
 h=(R('1.28')-R('.35')*U*(1-R('.125')*U))**2
 if U<=1:l=(R('1.28')-R('.155')*U-R('.235')*U**2)**2
 else:
  d=int(10**8*float(U)**(-1.4))+1
  while R(d,10**8)**5*U**7<1:d+=1
  while R(d-1,10**8)**5*U**7>=1:d-=1
  l=R('.7921')*R(d,10**8)
 bs=R('.246')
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
 P,D,A,G,M,den,addf,Mu=arr
 c0=cap(y0)-u0(x0,B0)**2
 c1=cap(y1)-u0(x0,B1)**2
 assert 0<c1<=c0 and 1/c1<27
 # monotone cap jump: min V132 vs T157b
 if clipped:H=np.minimum(0,G)
 else:H=np.minimum(combine(A,1/c0,1/c1),G)
 allowed=P+H
 if not upper:
  neg=np.maximum(0,-M)
  assert np.max(neg)<K and np.min(den)>K//25 and np.min(den-neg)>0
  allowed=allowed+Mu-((neg//64+1)**2//(den//4096)+1)
 if B0>=R('.52'):allowed=allowed+D
 if B0>=R('.90'):allowed=allowed+addf
 calls+=1;deep=max(dep,deep)
 if allowed.min()>guard:return allowed.min()
 if dep>=21 or (y1-y0<=R('.002') and B1-B0<=R('.0004')):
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
 if leftZ and p<R('.52')<q:m=R('.52')
 if leftZ and p<R('.90')<q:m=R('.90')
 if not leftZ:
  # interval boundaries selected for parameter jumps
  for a in [780,805,840,870,900,935,950]:
   if p<R(a,1000)<q:m=R(a,1000);break
 mm=2**62
 for s0,s1 in [(p,m),(m,q)]:
  I=tuple(split(V,i,(s0-p)/(q-p),(s1-p)/(q-p)) for V in A0)
  val=rec(I,y0 if leftZ else s0,y1 if leftZ else s1,s0 if leftZ else B0,s1 if leftZ else B1,x0,dep+1,ind=None,upper=upper,clipped=clipped)
  if val<=guard:return val
  mm=min(mm,val)
 return min(mm,guard+1 if np.all(allowed<=guard) else allowed[allowed>guard].min())
guard=50000
rows181=[[25,18,1594,742,6520],[25,22,1620,1062,8150],[40,22,1577,912,7300],[40,26,1639,1063,5700],[60,22,1522,733,6360],[60,26,1573,942,5100],[60,30,1624,865,5110],[60,35,1662,803,5670],[80,26,1505,837,5800],[80,30,1563,760,4530],[80,35,1604,698,4560],[100,30,1506,667,4040],[100,35,1548,606,4050],[100,40,1574,566,4050]]
@cache
@cache
def charge(L,U,j,disc=0):
 # cubic in s; lower by power requiring monotonic derivatives on [1,∞)
 if L<R('.77'):return R(0),R(0)
 G=R('.012')
 val=R(0)
 lam=1/(28-R('.0625')/(R('.00288')*(1+L)))
 cuts=6
 if L>=R('.94') and (j>=2 or L>=R('1.16')):
  j0=[74,74,65,56,45,38,31,26,22,16,13,11,8]
  j1=[76,75,66,54,42,33,19,14,10,7,5,4,3]
  if L<R('1.10'):j0=[51,51,51,55,54,46,39,31,23,18,17,15,13]
  zeta=R(j0[j] if L<R('1.35') else j1[j],100)
 else:zeta=R(1)
 for i in range(cuts):
  l=L+(U-L)*R(i,cuts);u=L+(U-L)*R(i+1,cuts)
  wr=max(0,l-1)**2*(l+1)+max(0,1-u)**2*(u+1)
  for p,a,k,m,h in rows181:
   w=(k*l*l+m*(l*l-1)+h*wr)/1000
   assert w>0
   if L<R('.94') or j<2 and L<R('1.16'):val=max(val,u**5*(1/w-R(p+12,1000)-R('.03475')))
   else:val=max(val,u*R(a,1000)**2*(1/(zeta/u**5+R(p+12,1000))-w))
  w=2*l*l+7*wr
  if L<R('.94') or j<2 and L<R('1.16'):val=max(val,u**5*(1/w-G-R('.03475')))
  else:
   p=w*(zeta/u**5+G)
   r=R(isqrt(int(p*10**16)),10**8)
   assert r*r<=p
   x0=R(G187[j][0]-10,1000)
   direct=max(0,1-r)**2*u/(R(53) if disc else R('23.6'))-lam*l**3*(x0-R('.25'))**2
   val=max(val,direct)
 if L<R('.94') or j<2 and L<R('1.16'):return val,R(0)
 return zeta-R('.03475')*L**5,val
def piece(x,v):
 p=list(map(R,[0,'.2','.33','.50','.60','.70','.73','.76','.80','.84','.87','.90','.94']))
 for j,l in enumerate(p[:-1]):
  if x<=p[j+1]:return R(v[j])+(R(v[j+1])-R(v[j]))*(x-l)/(p[j+1]-l)
 return 0
def step(out,j,br,L,U,x0,debug=False):
 global success,deep,calls
 c0,c1,p=angular(j,L,U)
 add=U<=R('.84') or L>=R('1.35')
 lam=1/(28-R('.0625')/(R('.00288')*(1+L)))
 cut=1 if x0>=R('.30') else 0
 zeta,bill=charge(L,U,j)
 c0-=zeta
 if L<R('.94'):
  h=max(piece(t,[0,10,10,10,'6.45','5.30','5.32','4.87','3.21','1.49','.30','.09',0]) for t in [L,U])/1000
  pp=min(piece(t,[0,'5.31','5.09','6.16','4.07','3.46','4.08','4.04','2.74','1.11','.03','-.02',0]) for t in [L,U])/1000
  bump=R('.00006' if L>=R('.84') else '.0023') if L<R('.9') else 0
  bump+=R('.002884')*max(0,min(U,4*(R('.90')-L)))
  bill=(2*(R('1.28')-R('.155')*L-R('.235')*L*L)*h+U*(bump-min(0,pp)))*(1-L*L)
  bill-=L*max(0,pp)*(1-U*U-U*R('.095'))
  if br!=0:bill*=U
 assert abs(c0)+abs(c1)<24 and abs(bill)<1
 V=list(asrow(xx(out,br,j,c0,c1,p,add,cut,lam)))
 V[0]=V[0]-refine(mat(out[len(out)-2]),bill)
 V.append(np.broadcast_to(refine(mat(out[len(out)-2]),max(0,bill-charge(L,U,j,1)[1]) if L>=R('.94') and (j>=2 or L>=R('1.16')) else R(0)),V[0].shape))
 V.append(np.broadcast_to(mat(out[len(out)-1]),V[0].shape))
 mm=rec(V,R('.5'),1,0,1,x0,debug=debug)
 if mm<=guard:return mm
 if L>=R('.77'):
  Z=tuple(a[...,0:1] for a in V)
  mm=min(mm,rec(Z,R('.5'),1,0,0,x0,clipped=True))
 if True:
  Z=tuple(a[...,14:15] for a in V)
  if br==0:
   sq=R('.27')+R('.22')*U+R('.12')*(1-U/R('.7'))-R('.5123')*(U*R('1.154')+R('.0625'))
   if sq>0:Z=(Z[0]+refine(Z[5],sq*sq),*Z[1:])
  if x0>=R('.27'):
   mm=min(mm,rec(Z,R('.5'),1,1,1,x0,upper=True))
  else:
   for j1 in range(10):
    I=tuple(split(Q,2,R(j1,10),R(j1+1,10)) for Q in Z)
    yl=min(R(1),x0*z00(x0)/R(2226+26*j1,10000))
    for p,q in [(R('.5'),yl),(yl,R(1))]:
     if p==q:continue
     J=tuple(split(Q,3,2*p-1,2*q-1) for Q in I)
     mm=min(mm,rec(J,p,q,1,1,x0,upper=True,clipped=(p==yl)))
 return mm
def cert(branches=(0,1,2,3,4,5),rows=range(13),lo=0,hi=3,debug=False):
 global calls,deep
 for br in branches:
  c=list(map(R,[0,'.7',1,'1.015','1.18','1.55','2.50']))
  a,b=c[br:br+2]
  f=lambda v:mainco(v,br<2)
  l=f(a);u=f(b)
  N,frames=src(make(br))
  M=exactbound(N,frames,l,u)
  ss=sorted({a,b}|{R(i,100) for i in range(106,171,2) if a<R(i,100)<b}|{R(i,1000) for i in (535,545,550,555,565,570,575,585,590,595,720,740,750,755,790,810,820,830,935,938,950,960,970,980,990,995,1005,1010,1020,1025,1040,1050) if a<R(i,1000)<b}|{R(i,100) for i in range(30,70,2) if a<R(i,100)<b}|{r for r in cuts if a<r<b}|{j for j in [R(i,100) for i in (20,33,50,60,70,73,76,77,80,84,87,90,92,93,94,108,110,115,135,140,155)] if a<j<b})
  print('start',br,flush=True)
  for j in rows:
   L=R(G187[j][0]-10,1000);U=R(G187[j][0],1000)
   sub=restr(M,1,(L-R('.25'))/R('.13'),(U-R('.25'))/R('.13'))
   v=[]
   calls=0;deep=0
   for H,W in zip(ss,ss[1:]):
    if j<4 and H>=R('.93') and W<=R('1.10'):continue
    if lo>H or hi<=H:continue
    P=restr(sub,0,(f(H)-l)/(u-l),(f(W)-l)/(u-l))
    mm=step(P,j,br,H,W,L,debug)
    if mm<=guard:print('ERROR',br,j,H,W,flush=True)
    v.append(mm)
   if not v:continue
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
 P=(dc*u*u+delta+eps-q*h*h*w)*(1+q*w)+R('.08')*u-R('.02')
 bound=sum(R(abs(v))*R('.25')**i*R('.524')**k*R('.199')**l for (i,j,k,l),v in P.items() if i>6)
 assert bound<R('.00006733'),float(bound)
 print('coefficient tail:',float(bound))
 for c,w in [(R('.285'),R('.002')),(R('.285'),-R('.171')),(R('.524'),-R('.026')),(R('.524'),-R('.199'))]:
  A=P.subs(C,c).subs(E,w)
  high={(i,j):v for (i,j,k,l),v in A.items() if i<=6}
  T0={(i,j):v for (_,_,i,j,_,_,_),v in D(c,w,0).items()}
  assert high==T0
Dtcheck()

def weightcheck():
 s=S.symbols('s')
 ar=[]
 for p,u,k,m,h in rows181+[[0,0,2000,0,7000]]:
  W=(k*s*s+m*(s*s-1)+h*(s-1)**2*(s+1))/1000
  P=Poly((R('.54')*R('1.12')*4+(R('.04675')+R(p,1000))*(1+s*s)**2)*W-(1+s*s)**2,s)
  for i in range(4):
   A,B=bintrans(7,R(77*i,400),R(77*(i+1),400))
   ar.append(min(A@np.array([P.nth(j) for j in range(8)],object))/B)
 print('min weight',float(min(ar)))
 assert min(ar)>0 and R('1.12')**2*(1+R('.77')**2)<2
weightcheck()

import sys
G186=json.load(open(sys.argv[1]))
cert(list(map(int,sys.argv[2:])) or range(6))

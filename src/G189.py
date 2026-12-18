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
 return b**6*w+b**4*(-R('.00935')*y*y+R('.1617')*y-R('1.01415')*C+E-R(12923,6400))+b**3*C/10+b**2*(R('.2156')*y-R('1.13915'))+b/10-R('.0224')+err
@cache
def carrier(right,sg):
 A=recover(G186[sg],right)
 return sum((R(int(v),10**13)*((x-R('.15'))/R('.23'))**i*(50*b-10)**j*t**k) for (i,j,k),v in np.ndenumerate(A) if v)
def dx(high,sg):
 F0=([[ -31625,45108,-9659,36,-11040,11172,-29,0,-202,1,0,0,5,0,0,0],[-28187,44362,-10006,-1,-10142,11400,-10,0,-201,1,0,0,5,0,0,0]], [[-1422,2578,-103,0,-2352,1156,0,0,-201,0,0,0,5,0,0,0],[794,2411,-108,0,-1192,1183,0,0,-201,0,0,0,5,0,0,0]])[high][sg]
 lo,hi=(R('.21821'),R('.22')) if high else (R('.20'),R('.21721'))
 return (sum(a*(100*x-24)**(i//4)*((b-lo)/(hi-lo))**(i%4) for i,a in enumerate(F0))-36)/10**8
def pcheck():
 for sg in range(2):
  D=carrier(0,sg)
  v=x*b;S0=1-v/2+v*v/8
  d=D.diff(t)
  for high in (0,1):
   L,U=(R('.218218'),R('.223607')) if high else (R('.213201'),R('.218218'))
   lo,hi=(R('.21821'),R('.22')) if high else (R('.20'),R('.21721'))
   P=R('.298')*(x-L)*(x-U)-D.compose(t,S0)-dx(high,sg)
   for Q in [P,d]:
    n0,Z=Q.clear_denoms()
    X=np.zeros(tuple(i+1 for i in Q.degrees()[:3]),object)
    for k,v in Z.items():X[k[:3]]=int(v)
    for i,lr in enumerate([(R('.97'),1),(R('.24'),R('.25')),(lo,hi)]):
     M,m=bintrans(X.shape[i]-1,*lr)
     X=np.moveaxis(np.tensordot(M,X,axes=(1,i)),0,i);n0*=m
    print('px',sg,high,float(X.min()/n0),flush=True)
    assert X.min()>0

def make(br):
 right=br>=2
 n=1+t if right else t
 d=1-t if right else T.one
 X=(x-R('.224'))/R('.156');tau=X*(1+R('.35')*(1-X))
 z0=R('.93')+R('.03')*tau
 Z=R('.22')+z*(z0-R('.22'));v=x*b;a=b*y;B=b*b*y
 dz=z0-Z
 Fdisp=dz*(R('2.4')*tau+(1-tau)*(R('1.75')+3*dz))
 # F uses Z=.22+beta(z_0-.22), no z above z_0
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
 hh=R('1.28')*d*d-R('.32')*n*(d-R('.11')*n);fh=R('.345')*d+R('.735')*n
 ph=n*n*(R('.735')**2*d+R('.32')**2*(d-R('.11')*n))
 f=r*fl+(1-r)*fh
 H=r*d*d*hl+(1-r)*hh
 pp=r*pl*d+(1-r)*ph-h*n*d*(d if right else n)
 q=n*n-d*d;de=q+v*n*d;div=d-v*n
 # clear by n*d^5*(d-v*n) (divide first by n on short branch)
 base=-de*pp
 base+=q*d*(f*f-R('.2401')*d*d)
 base+=d**4*R('.98')*B*(f-R('.49')*d)
 expc=R('.01485') if right else R('.01523')
 base+=d**3*q*(R('.1078')*B+expc*B**2)
 base+=2*d**4*B*((R('.1078')*B+R('.01485')*B**2)*d-(R('.11')*B+R('.02819')*B**2)*f)
 base-=b*n**3*d*d*Fdisp*(x*Z-a)
 base-=R('.135')*d**5*(x-b-xc*b**3)**2
 base-=R('.003')*(n+d)*d*d*((n-d+v*d/2)**2+(T.zero if right else (d-n)*v*v/4))
 if right:base-=R('.02')*d*(n-d)**4
 mult=n*div
 ps=de*d**3 if right else de*n*n
 base-=R('.000001')*(q if right else -q)*(n*d*(d if right else n))+R('.000001')*v*n*d*(n*d*(d if right else n))
 A=[base*mult-n*H*H*de]
 # D- split into x-free and additive slope, base in A[0]
 A.append(mult*ps*r*R('.08')*(x-R('.224')))
 A.append(mult*ps*r*(R('.035')*(x-R('.255'))+R('.00248')))
 A.append(mult*ps*r*R('.004055'))
 for sg,E in enumerate([R('.002'),-R('.171')]):
  DD=D(xc,E,R('.000030'))
  A.append(mult*((carrier(int(right),sg)+rho*dx(high,sg))*d**5-ps*r*DD))
  if not right:
   DL=D(R('.521'),E-R('.028'),-R('.000030'))
   A.append(mult*((carrier(int(right),sg)+rho*dx(high,sg))*d**5-ps*r*DL))
 # square positive branch and clip
 U=Z*n+B*d;u0=z0*n+B*d
 a1=f-R('.510')*U
 A.append(mult*R('.2156')*B*d**3*(U-d)**2)
 A.extend([mult*2*d**3*Y for Y in [a1**2,2*a1*U,U**2,a1,U,1]])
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
def exactbound(N,frames,v0,v1,X0=R('.224'),X1=R('.38')):
 # exact x,b,y,t on master intervals, local native y and b? common soon.
 mats=[]
 for n,lr in zip((N,10,8,3),[(v0,v1),(X0,X1),(bl,bh),(R('.5'),1)]):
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
def xx(out,br,j,c0,c1,p,cut):
 d=len(out)-13
 P=mat(out[0])+mat(out[1+cut])+np.minimum.reduce([mat(out[j]) for j in range(4,d)])
 sq=[mat(out[d+i]) for i in range(7)]
 j=d+7
 num=refine(mat(out[j]),c0)+refine(mat(out[j+1]),c1)
 alt=refine(refine(mat(out[j+2]),p)-mat(out[j+3]),c0)+refine(refine(mat(out[j+4]),p)-mat(out[j+5]),c1)
 D=list(asrow([P,num,alt]+sq))
 assert all(np.abs(Q).max()<=4*K for Q in D)
 return D
@cache
def rate(Y):return max([R(0)]+[R(z,10000) for a,z in [(802,10),(870,18),(924,30),(962,42)] if Y>=R(a,1000)])
@cache
def cap(y):
 m=min(R("1.330"),R("1.289")-R(".85")*(y-R(".85")),R("1.217")-R("1.83")*(y-R(".90")),R("1.104")-R("2.66")*(y-R(".95")),R("1.015")-R("3.18")*(y-R(".98")))
 return max(R(".96"),m)
def z00(x):
 t=(x-R('.224'))/R('.156')
 return R('.93')+R('.03')*t*(1+R('.35')*(1-t))
def u0(x,b):
 return R('.22')+b*(z00(x)-R('.22'))

# Input G187 coefficient table
G187=[list(map(int,row.split())) for row in """230 557 1162 1286 1250 1451 1464 1595 1601 1897 1867 2603 2575 3704 3711 4890 4896 6088 6117 6682 6673 7229 7216 7760 7746 8248 8237 8695 8682 9120 9107 9461 9450 9774 9762 9998 9987 10162 10152 10223 10213 10157 10147 10015 10008 9783 9776 9494 9487 9146 9139 8738 8731 8267 8260 7733 7726 7133 7127 6466 6460 5730
240 570 1170 1293 1258 1456 1469 1596 1603 1897 1868 2598 2571 3691 3698 4867 4870 6043 6058 6616 6601 7150 7134 7662 7649 8116 8102 8550 8535 8911 8898 9234 9221 9469 9456 9633 9620 9682 9669 9615 9603 9437 9426 9202 9191 8907 8897 8552 8542 8135 8125 7653 7643 7105 7096 6490 6481 5804 5796 5047 5038 4215
250 581 1187 1309 1274 1468 1481 1604 1611 1902 1874 2596 2570 3677 3684 4839 4843 5990 6001 6550 6535 7076 7059 7551 7536 7993 7978 8382 8368 8717 8703 8973 8960 9150 9137 9205 9192 9136 9124 8974 8962 8753 8742 8473 8462 8131 8120 7726 7716 7257 7247 6720 6710 6115 6105 5438 5429 4688 4680 3863 3855 2960
260 593 1204 1325 1290 1480 1493 1612 1619 1906 1879 2593 2568 3661 3668 4809 4813 5933 5941 6481 6465 6985 6971 7434 7419 7850 7836 8196 8182 8476 8462 8671 8657 8737 8723 8666 8653 8518 8505 8311 8298 8043 8032 7714 7703 7321 7310 6862 6852 6336 6325 5739 5729 5070 5060 4326 4317 3506 3497 2606 2598 1625
280 614 1837 2044 2010 2357 2371 2605 2613 2934 2908 3690 3668 4841 4843 6046 6023 7161 7156 7702 7682 8170 8150 8590 8569 8945 8924 9205 9184 9321 9299 9278 9256 9177 9156 9016 8996 8793 8774 8507 8488 8155 8137 7735 7718 7245 7228 6683 6667 6045 6030 5331 5316 4537 4523 3660 3646 2698 2685 1648 1636 507
300 633 1870 2073 2040 2376 2390 2613 2621 2934 2909 3672 3652 4793 4792 5946 5913 7012 7004 7487 7465 7897 7876 8232 8210 8456 8433 8477 8454 8428 8406 8321 8299 8153 8132 7923 7903 7628 7609 7265 7247 6833 6816 6329 6312 5751 5735 5095 5080 4359 4345 3541 3527 2637 2623 1644 1631 560 548 -759 -769 -2239
320 652 2524 2811 2779 3267 3281 3614 3622 3965 3942 4764 4746 5952 5948 7126 7089 8179 8169 8629 8606 8979 8956 9160 9135 9189 9166 9161 9138 9072 9050 8921 8900 8705 8685 8422 8403 8070 8052 7646 7628 7148 7131 6572 6556 5916 5900 5178 5162 4353 4338 3439 3425 2433 2420 1209 1200 -279 -536 -2501 -2879 -5043
340 669 2554 2834 2804 3276 3291 3609 3617 3951 3929 4727 4708 5877 5870 6985 6945 7936 7923 8292 8269 8435 8410 8469 8445 8445 8422 8361 8339 8215 8193 8004 7984 7726 7706 7378 7359 6958 6940 6462 6445 5888 5871 5232 5216 4492 4477 3664 3649 2745 2731 1667 1666 284 271 -1318 -1330 -3053 -3064 -4927 -4937 -6944
350 677 2594 2869 2839 3299 3313 3619 3627 3953 3931 4711 4691 5831 5833 6929 6900 7807 7821 8100 8093 8217 8202 8244 8230 8215 8201 8126 8113 7976 7963 7761 7748 7479 7466 7127 7115 6703 6692 6204 6193 5626 5615 4967 4957 4110 4102 3088 3080 1959 1952 640 629 -899 -910 -2571 -2581 -4381 -4390 -6334 -6342 -8598
360 685 2856 3163 3134 3651 3664 4012 4019 4345 4323 5098 5077 6204 6206 7273 7243 8023 8039 8280 8263 8344 8330 8350 8336 8297 8284 8185 8172 8009 7997 7769 7756 7460 7448 7080 7068 6626 6615 6096 6085 5485 5475 4708 4699 3739 3732 2665 2658 1429 1417 -47 -57 -1653 -1663 -3397 -3405 -5282 -5289 -7486 -7499 -9915
370 693 2869 3172 3144 3649 3662 4002 4010 4330 4308 5069 5048 6153 6151 7176 7150 7808 7823 8007 7994 8046 8033 8029 8016 7954 7941 7818 7805 7618 7606 7352 7340 7016 7005 6609 6598 6126 6115 5564 5554 4874 4866 3961 3953 2944 2937 1797 1786 389 379 -1150 -1159 -2823 -2832 -4707 -5192 -7599 -8055 -10702 -11130 -14025
380 701 2881 3179 3152 3646 3659 3990 3998 4312 4291 5038 5016 6098 6087 7048 7040 7590 7605 7734 7720 7751 7738 7712 7699 7614 7602 7455 7443 7231 7219 6939 6928 6577 6566 6142 6131 5629 5619 5032 5024 4176 4169 3218 3211 2152 2146 826 816 -642 -651 -2244 -2530 -4649 -5079 -7429 -7832 -10417 -10795 -13622 -13977 -17052""".splitlines()]
cuts=[84,88,95,100,103,110,120,130,140,145,150,155,160,165,170,175,180,185,190,195,200,205,210,215,220,225,230,235,240,245,250]
cuts=[R(k,100) for k in cuts]
def angular(j,L,U):
 X,p=[R(c,1000) for c in G187[j][:2]]
 if L<R('.84'):return R(0),R(0),p
 i=max(i for i,m in enumerate(cuts) if m<=L)
 assert U<=cuts[i+1]
 p0=R(G187[j][2+2*i],10000);p1=R(G187[j][3+2*i],10000)
 c=min(p0+(p1-p0)*(1/a-1/cuts[i])/(1/cuts[i+1]-1/cuts[i]) for a in (L,U))
 if j>=9 and L>=1:
  t=R('.70')*(1-L**-2)
  c+=R('.06')*sum(t**i/factorial(i) for i in range(6))
 h=(R('1.28')-R('.32')*U*(1-R('.11')*U))**2
 if U<=1:l=(R('1.28')-R('.155')*U-R('.235')*U**2)**2
 else:
  d=int(10**8*float(U)**(-1.4))+1
  while R(d,10**8)**5*U**7<1:d+=1
  while R(d-1,10**8)**5*U**7>=1:d-=1
  l=R('.7921')*R(d,10**8)
 bs=R('.22')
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
 P,A,G=arr[:3]
 c0=cap(y0)-u0(x0,B0)**2
 c1=cap(y1)-u0(x0,B1)**2
 assert 0<c1<=c0 and 1/c1<27
 # monotone cap jump: min V132 vs T157b
 if clipped:H=np.minimum(0,G)
 else:H=np.minimum(combine(A,1/c0,1/c1),G)
 allowed=P+H
 if not upper:
  dll,UU,UV,VV,G0,G1,C=arr[3:]
  rr=rate(y0)
  T=G0+refine(G1,rr)
  assert T.min()>-K//2 and C.min()>K and C.max()<3*K
  old=(np.maximum(-T,0)>>5)+1
  corr=old**2//(C>>10)+1
  allowed=allowed+dll+UU+refine(UV,rr)+refine(VV,rr*rr)-corr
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
  for a in [802,870,924,962,700,900]:
   if p<R(a,1000)<q:m=R(a,1000);break
 mm=2**62
 for s0,s1 in [(p,m),(m,q)]:
  I=tuple(split(V,i,(s0-p)/(q-p),(s1-p)/(q-p)) for V in A0)
  val=rec(I,y0 if leftZ else s0,y1 if leftZ else s1,s0 if leftZ else B0,s1 if leftZ else B1,x0,dep+1,ind=None,upper=upper,clipped=clipped)
  if val<=guard:return val
  mm=min(mm,val)
 return min(mm,guard+1 if np.all(allowed<=guard) else allowed[allowed>guard].min())
guard=50000
def step(out,j,br,L,U,x0,debug=False):
 global success,deep,calls
 c0,c1,p=angular(j,L,U)
 c0+=R('.03475')*L**5
 assert 0<=c0 and c0+c1<1 and c1>=0
 cut=(1 if x0>=R('.255') else 0)
 V=xx(out,br,j,c0,c1,p,cut)
 pts=[R('.5'),R('.802'),R('.870'),R('.924'),R('.962'),ycap]
 m=2**62
 for y0,y1 in zip(pts,pts[1:]):
  V0=[split(A,-2,2*y0-1,2*y1-1) for A in V]
  m=min(m,rec(tuple(a[...,0:1] for a in V0),y0,y1,0,0,x0,clipped=True))
  m=min(m,rec(tuple(a[...,14:15] for a in V0[:3]),y0,y1,1,1,x0,upper=True))
  m=min(m,rec(V0,y0,y1,0,1,x0))
  if m<=guard: return m
 return m
def cert(branches=(0,1,2,3,4),rows=range(12),lo=0,hi=3,debug=False):
 global calls,deep
 for br in branches:
  c=[R(0),max(R('.94'),lo),R(1) if hi>=1 else hi,R('1.015'),R('1.10'),R('2.5')];a,b=c[br:br+2]
  f=lambda v:mainco(v,br<2)
  l=f(a);u=f(b)
  N,frames=src(make(br))
  M=exactbound(N,frames,l,u)
  ss=sorted({a,b}|{r for r in cuts if a<r<b}|{j for j in [R('1.015'),R('1.18')] if a<j<b})
  for j in rows:
   L=R(G187[j-1][0] if j else 224,1000);U=R(G187[j][0],1000)
   if j==3: pass
   sub=restr(M,1,(L-R('.224'))/R('.156'),(U-R('.224'))/R('.156'))
   v=[]
   calls=0;deep=0
   s1=sorted(set(ss+([R('.9')] if br==1 else [R('1.05')] if br==3 else [])+([R('1.525'),R('1.575'),R('1.625'),R('1.675'),R('1.725')] if j>=9 and br==4 else [])))
   if j>=4 and br==4:s1=sorted(set(s1+[R(i,100) for i in (125,135)]))
   if j>=4 and br==3:s1=sorted(set(s1+[R(i,100) for i in (107,114)]))
   s1=sorted(set(s1+[v for v in [R('.94'),R('.97'),R('.98'),R('.99'),R('1.005'),R('1.010'),R('1.013'),R('1.017'),R('1.020'),R('1.023')] if a<v<b]))
   for H,W in zip(s1,s1[1:]):
    if lo>H or hi<=H:continue
    mm=2**62
    for ll,rr in ([(L,R('.255')),(R('.255'),U)] if j==3 else [(L,U)]):
     sub=restr(M,1,(ll-R('.224'))/R('.156'),(rr-R('.224'))/R('.156'))
     P=restr(sub,0,(f(H)-l)/(u-l),(f(W)-l)/(u-l))
     mm=min(mm,step(P,j,br,H,W,ll,debug))
    if mm<=guard:print('ERROR',br,j,H,W,flush=True)
    v.append(mm)
   assert deep<=22
   assert min(v)>guard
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
 P=(dc*u*u+delta+eps-q*h*h*w)*(1+q*w)+u/10-R('.0224')
 bound=sum(R(abs(v))*R('.22')**i*R('.521')**k*R('.199')**l for (i,j,k,l),v in P.items() if i>6)
 assert bound<R('.000028'),float(bound)
 print('coefficient tail:',float(bound))
 for c,w in [(R('.082'),R('.002')),(R('.082'),-R('.171')),(R('.521'),-R('.026')),(R('.521'),-R('.199'))]:
  A=P.subs(C,c).subs(E,w)
  high={(i,j):v for (i,j,k,l),v in A.items() if i<=6}
  T0={(i,j):v for (_,_,i,j,_,_,_),v in D(c,w,0).items()}
  assert high==T0
Dtcheck()

import sys
G186=json.load(open(sys.argv[1]))
pcheck()
for bl,bh,xc,ycap,high in [(R('.2188'),R('.22'),R('.338'),R('.99'),1),(R('.2132'),R('.21536'),R('.285'),R('.991'),0),(R('.20'),R('.2132'),R('.082'),R('.991'),0)]:
 print('cell',bl,bh,xc,ycap,flush=True)
 rho=R('.92') if bl>R('.21') else 0
 cert(branches=[2,3,1],rows=[2],lo=R('.98'),hi=R('1.10'))
 rho=0
 cert(branches=[1],rows=[2],lo=R('.94'),hi=R('.98'))

for bl,bh,xc,ycap,high in [(R('.21721'),R('.22'),R('.338'),R(1),1),(R('.20'),R('.21721'),R('.082'),R(1),0)]:
 print('cell',bl,bh,xc,ycap,flush=True)
 rho=0
 cert(branches=[2,3,1],rows=[3],lo=R('.94'),hi=R('1.10'))

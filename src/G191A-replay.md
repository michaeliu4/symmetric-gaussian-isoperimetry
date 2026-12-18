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
def make(br):
 right=br>=2
 n=1+t if right else t
 d=1-t if right else T.one
 X=(x-R('.15'))/R('.074');tau=T.zero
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
 base-=(R('.047') if br==1 else R('.135'))*d**5*(x-b)**2
 base-=R('.003')*(n+d)*d*d*((n-d+v*d/2)**2+(T.zero if right else (d-n)*v*v/4))
 if right:base-=R('.02')*d*(n-d)**4
 mult=n*div
 ps=de*d**3 if right else de*n*n
 base-=R('.000001')*(q if right else -q)*(n*d*(d if right else n))+R('.000001')*v*n*d*(n*d*(d if right else n))
 A=[base*mult-n*H*H*de]
 # D- split into x-free and additive slope, base in A[0]
 A.append(mult*ps*r*(R('.10')*(x-R('.224'))))
 A.append(mult*ps*r*(R('.035')*(x-R('.255'))+R('.00248')))
 A.append(mult*ps*r*R('.004055'))
 for sg,E in enumerate([R('.002'),-R('.171')]):
  DD=D(R('.082'),E,R('.000030'))
  A.append(mult*(carrier(int(right),sg)*d**5-ps*r*DD))
  if not right:
   DL=D(R('.521'),E-R('.028'),-R('.000030'))
   A.append(mult*(carrier(int(right),sg)*d**5-ps*r*DL))
 # square positive branch and clip
 U=Z*n+B*d;u0=z0*n+B*d
 if br==1:A[0]+=mult*R(".2156")*B*d**3*(U-d)**2
 m=R('.510')
 a1=f-m*U; a2=fl-m*u0
 A.append(mult*2*d**3*(a1*a1-a2*a2))
 A.append(mult*4*d**3*((a1-a2)*U))
 A.append(mult*2*d**3*(a2*a2))
 A.append(mult*R(".2156")*B*d**3*(U-d)**2 if br==1 else mult*d*R(1))
 # Angular lower gamma=(c0+c1 r) times V0 or Vhi; already enabled
 G=d**6*div
 A.extend([G*(x*Z-a)**2,G*(x*Z-a)**2*r,G*x,G*x*x,G*x*r,G*x*x*r])
 if br==0:
  for i in range(len(A)-6):A[i]=A[i].exquo(n)
 assert all(v<=h0 for P in A for v,h0 in zip(P.degrees(),[49,10,8,3,3,2,1]))
 A.append(G)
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
def exactbound(N,frames,v0,v1,X0=R('.15'),X1=R('.224')):
 # exact x,b,y,t on master intervals, local native y and b? common soon.
 mats=[]
 for n,lr in zip((N,10,8,3),[(v0,v1),(X0,X1),(R('.20'),R('.22')),(R('.5'),1)]):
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
def xx(out,br,j,c0,c1,p,add=False,cut=0):
 # Y spaces
 d=len(out)-11
 B0=mat(out[0])+mat(out[1+cut])
 B=np.minimum.reduce([mat(out[j]) for j in range(4,d)])
 B0=B0+B+mat(out[d])
 Delta=mat(out[d+1])
 if add:B0=B0+mat(out[d+2])
 num=refine(mat(out[d+4]),c0)+refine(mat(out[d+5]),c1)
 alt=refine(refine(mat(out[d+6]),p)-mat(out[d+7]),c0)+refine(refine(mat(out[d+8]),p)-mat(out[d+9]),c1)
 assert all(np.abs(Q).max()<=4*K for Q in (B0,Delta,num,alt))
 return (B0,Delta,num,alt)
@cache
def rate(Y):return max([R(0)]+[R(z,10000) for a,z in [(802,10),(870,18),(924,30),(962,42)] if Y>=R(a,1000)])
@cache
def cap(y):
 m=min(R("1.330"),R("1.289")-R(".85")*(y-R(".85")),R("1.217")-R("1.83")*(y-R(".90")),R("1.104")-R("2.66")*(y-R(".95")),R("1.015")-R("3.18")*(y-R(".98")))
 return max(R(".96"),m)
def z00(x):
 t=0
 return R('.93')+R('.03')*t*(1+R('.35')*(1-t))
def u0(x,b):
 return R('.22')+b*(z00(x)-R('.22'))

# Input G187 coefficient table
G187=[list(map(int,row.split())) for row in """160 446 596 810 800 1023 1046 1175 1138 1359 1372 1525 1532 1844 1812 2594 2562 3769 3775 5039 5043 6322 6349 6984 6984 7612 7612 8231 8233 8840 8835 9409 9396 9955 9942 10484 10471 10996 10982 11490 11476 11963 11951 12374 12363 12763 12753 13131 13120 13477 13467 13794 13786 14039 14031 14259 14250 14454 14445 14623 14615 14703 14696 14748 14741 14763
170 466 608 824 813 1037 1060 1189 1152 1370 1384 1534 1541 1851 1820 2595 2565 3762 3768 5021 5026 6294 6321 6950 6950 7573 7574 8188 8188 8768 8756 9322 9308 9859 9845 10380 10365 10882 10868 11345 11334 11762 11751 12157 12145 12529 12518 12874 12865 13143 13134 13385 13376 13600 13591 13767 13759 13856 13848 13914 13906 13916 13909 13825 13817 13694
180 484 621 839 828 1052 1074 1203 1166 1382 1395 1543 1550 1858 1827 2597 2567 3754 3761 5003 5007 6264 6291 6915 6915 7532 7534 8128 8117 8689 8676 9234 9220 9763 9748 10275 10260 10738 10726 11162 11150 11564 11552 11943 11931 12259 12250 12530 12520 12773 12763 12969 12960 13083 13074 13164 13156 13167 13158 13095 13087 12934 12926 12686 12678 12392
190 501 634 854 843 1068 1089 1217 1180 1394 1407 1552 1559 1865 1834 2598 2569 3746 3753 4984 4987 6232 6259 6878 6878 7487 7479 8057 8044 8608 8594 9145 9130 9665 9650 10136 10124 10569 10557 10979 10966 11363 11353 11666 11656 11941 11931 12188 12177 12337 12328 12450 12440 12487 12477 12445 12435 12298 12289 12078 12069 11809 11800 11486 11480 11071
200 516 647 870 858 1084 1105 1232 1195 1407 1420 1561 1568 1872 1841 2599 2570 3736 3744 4963 4966 6199 6227 6839 6840 7424 7414 7984 7970 8527 8512 9055 9040 9542 9530 9983 9970 10402 10389 10787 10775 11097 11086 11380 11368 11606 11595 11756 11746 11858 11848 11856 11846 11763 11753 11583 11573 11354 11345 11031 11024 10643 10636 10200 10193 9699
210 531 661 886 874 1100 1121 1247 1211 1419 1432 1570 1577 1879 1848 2600 2571 3726 3735 4942 4944 6165 6193 6794 6786 7360 7347 7909 7894 8443 8428 8948 8936 9398 9385 9826 9813 10217 10205 10536 10524 10827 10815 11040 11029 11196 11185 11263 11252 11244 11233 11111 11101 10921 10913 10626 10618 10275 10267 9867 9859 9399 9392 8872 8865 8283
220 544 676 902 890 1116 1137 1262 1226 1431 1444 1579 1586 1885 1855 2600 2572 3715 3724 4918 4921 6129 6157 6737 6728 7293 7278 7832 7817 8358 8342 8819 8806 9256 9242 9661 9649 9991 9979 10292 10280 10506 10494 10672 10660 10723 10711 10671 10659 10545 10533 10305 10296 10006 9998 9650 9642 9235 9227 8759 8751 8220 8212 7618 7610 6949
224 550 693 921 909 1135 1156 1281 1245 1448 1460 1593 1599 1896 1866 2605 2576 3712 3718 4904 4910 6109 6140 6720 6713 7274 7261 7810 7797 8323 8312 8777 8766 9210 9198 9590 9580 9913 9903 10192 10183 10384 10375 10505 10496 10525 10516 10432 10423 10266 10260 10011 10005 9699 9694 9329 9324 8899 8894 8408 8402 7853 7848 7233 7228 6547""".splitlines()]
cuts=[70,77,84,88,95,100,103,110,120,130,140,145,150,155,160,165,170,175,180,185,190,195,200,205,210,215,220,225,230,235,240,245,250]
cuts=[R(k,100) for k in cuts]
def angular(j,L,U):
 X,p=[R(c,1000) for c in G187[j][:2]]
 if L<R('.70'):return R(0),R(0),p
 i=max(i for i,m in enumerate(cuts) if m<=L)
 assert U<=cuts[i+1]
 p0=R(G187[j][2+2*i],10000);p1=R(G187[j][3+2*i],10000)
 c=min(p0+(p1-p0)*(1/a-1/cuts[i])/(1/cuts[i+1]-1/cuts[i]) for a in (L,U))
 if j>=9 and L>=R('1.10') and U<=R('1.90'):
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
 price=R('1.005')*bs**2*U**5/((1-bs*U*X)**2*(1-bs*U*p))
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
  for a in [802,870,924,962,700,900]:
   if p<R(a,1000)<q:m=R(a,1000);break
 mm=2**62
 for s0,s1 in [(p,m),(m,q)]:
  I=tuple(split(V,i,(s0-p)/(q-p),(s1-p)/(q-p)) for V in A0)
  val=rec(I,y0 if leftZ else s0,y1 if leftZ else s1,s0 if leftZ else B0,s1 if leftZ else B1,x0,dep+1,ind=None,upper=upper,clipped=clipped)
  if val<=guard:return val
  mm=min(mm,val)
 return min(mm,guard+1 if np.all(allowed<=guard) else allowed[allowed>guard].min())
guard=45000
rows181=[[25,18,1594,742,6520],[25,22,1620,1062,8150],[40,22,1577,912,7300],[40,26,1639,1063,5700],[60,22,1522,733,6360],[60,26,1573,942,5100],[60,30,1624,865,5110],[60,35,1662,803,5670],[80,26,1505,837,5800],[80,30,1563,760,4530],[80,35,1604,698,4560],[100,30,1506,667,4040],[100,35,1548,606,4050],[100,40,1574,566,4050]]
@cache
def leg(L,U,zeta,dx0,dx1):
 worst=R(0)
 for i in range(8):
  l=L+(U-L)*R(i,8);u=L+(U-L)*R(i+1,8)
  for p,a,k,m,h in rows181:
   w=(k*l*l+m*(l*l-1)+h*(l-1)**2*(l+1))/1000
   fee=u*R(a,1000)**2*(1/(zeta/u**5+R(p+12,1000))-w)
   money=R('.135')-u**2/(28-R('.05')/(R('.00288')*(1+u)))
   fee=max(fee,0)
   fee-=money*l*dx0**2 if money>=0 else money*u*dx1**2
   worst=max(worst,fee)
  z=(2*l*l+7*(l-1)**2*(l+1))*(zeta/u**5+R('.012'))
  w=int(10**7*float(z)**.5)
  while R(w,10**7)**2>z:w-=1
  fee=(max(0,1-R(w,10**7))**2/22)*u-R('.135')*l*dx0**2
  worst=max(worst,fee)
 return worst

def recup(P,L,U,x0,xc,y0,y1,cc,dep=0):
 global calls,deep
 calls+=1;deep=max(dep,deep)
 m=min(cap(y0),2*y1)
 rt=int(10**8*float(m)**.5)+1
 assert R(rt,10**8)**2>=m
 zp=R(rt,10**8)
 g0=R('.93')*L+R('.04')*y0
 g1=zp*U+R('.0484')*y1
 if xc*zp<R('.20')*y0:return K
 t=max(0,R('.27')+R('.22')*U-(R('.510')-rate(y0))*g1)
 dl=R('.2156')*R('.04')*y0*max(0,g0-1,1-g1)**2
 c=cc*max(0,x0*R('.93')-R('.22')*y1)**2/(m-R('.93')**2)
 fee=fix(((2*t*t+dl)*L+c)*(1-U*R('.22')*xc),K)
 v=P.min()+fee
 if v>guard:return v
 if dep>=13:
  print('upfail',float(y0),float(y1),float(L),float(U),float(x0),float(P.min()/K),float(fee/K),np.unravel_index(np.argmin(P),P.shape),flush=True)
  return v
 mm=2**62
 w=(y0+y1)/2
 for l,u in [(y0,w),(w,y1)]:
  val=recup(split(P,-2,(l-y0)/(y1-y0),(u-y0)/(y1-y0)),L,U,x0,xc,l,u,cc,dep+1)
  if val<=guard:return val
  mm=min(mm,val)
 return mm
def step(out,j,br,L,U,x0,debug=False):
 global success,deep,calls
 c0,c1,p=angular(j,L,U)
 assert abs(c0)+c1<12 and c1>=0
 add=True
 # full square credit where exact sign; clipped z>=z0 retains none.
 bill=R(0)
 cut=(1 if x0>=R('.255') else 0)+(1 if x0>=R('.30') else 0)
 if L>=R(".70"):c0+=R(".03475")*L**5
 assert abs(c0)+c1<12
 if L<R('.90'):
  bump=(R('.0023') if L<R('.70') else R('.00006') if L>=R('.84') else R('.0023')+(L-R('.70'))*(R('.00090')-R('.0023'))/R('.06') if L<R('.76') else R('.00090')+(L-R('.76'))*(R('.00006')-R('.00090'))/R('.08'))+R('.002884')*min(U,4*(R('.90')-L))
  bill=bump*U**(1 if br==0 else 2)*(1-L*L)
 V=list(asrow(xx(out,br,j,c0,c1,p,add,cut)))
 V[0]=V[0]-refine(mat(out[len(out)-1]),bill)
 if c0+c1<=0:V[2]=np.zeros_like(V[2])
 mm=rec(V,R('.5'),1,0,1,x0,debug=debug)
 if mm<=guard:return mm
 if L>=R('.70'):
  Z=tuple(a[...,0:1] for a in V)
  mm=min(mm,rec(Z,R('.5'),1,0,0,x0,clipped=True))
 if True:
  Z=tuple(a[...,14:15] for a in V)
  if add:Z=(Z[0]-mat(out[len(out)-9])[...,14:15],*Z[1:])
  if br==1:assert c0+c1>=0
  if br==1:
   PP=Z[0]-mat(out[len(out)-8])[...,14:15]
   xc=R(G187[j][0],1000)
   if L>=R('.93') and x0<=R('.20'):
    PP1=split(PP,2,0,R('.80'))
    mm=min(mm,recup(PP1,L,U,x0,xc,R(".5"),R(1),c0+c1))
    PP=split(PP,2,R('.80'),1)
    PP=PP+fix(R('.000375')*(1-U*U-U*R('.22')*xc)*L**3*(1-U*R('.22')*xc),K)
   mm=min(mm,recup(PP,L,U,x0,xc,R(".5"),R(1),c0+c1))
  else:mm=min(mm,rec(Z,R(".5"),1,1,1,x0,upper=True,clipped=True))
 return mm
def cert(branches=(0,1,2,3,4),rows=range(12),lo=0,hi=3,debug=False):
 global calls,deep
 for br in branches:
  c=[R(0),R('.7'),R(1),R('1.015'),R('1.18'),R('2.5')];a,b=c[br:br+2]
  f=lambda v:mainco(v,br<2)
  l=f(a);u=f(b)
  N,frames=src(make(br))
  M=exactbound(N,frames,l,u)
  ss=sorted({a,b}|{r for r in cuts if a<r<b}|{j for j in [R('1.015'),R('1.18')] if a<j<b})
  for j in rows:
   L=R(G187[j-1][0] if j else 150,1000);U=R(G187[j][0],1000)
   # all x rows
   sub=restr(M,1,(L-R('.15'))/R('.074'),(U-R('.15'))/R('.074'))
   v=[]
   calls=0;deep=0
   s1=sorted(set(ss+([R('.9'),R('.94')] if br==1 else [R('1.05')] if br==3 else [])+([R('1.525'),R('1.575'),R('1.625'),R('1.675'),R('1.725')] if j>=9 and br==4 else [])))
   if br==1:s1=sorted(set(s1+[R(i,100) for i in (72,74,76,79,80,81,82,83,85,86,87,89,91,92,93)]))
   if j>=4 and br==4:s1=sorted(set(s1+[R(i,100) for i in (125,135)]))
   if j>=4 and br==3:s1=sorted(set(s1+[R(i,100) for i in (107,114)]))
   for H,W in zip(s1,s1[1:]):
    if H>=R(".94"):continue
    if lo>H or hi<=H:continue
    mm=2**62
    for ll,rr in ([(L,R('.255')),(R('.255'),U)] if False else [(L,U)]):
     sub=restr(M,1,(ll-R('.15'))/R('.074'),(rr-R('.15'))/R('.074'))
     P=restr(sub,0,(f(H)-l)/(u-l),(f(W)-l)/(u-l))
     mm=min(mm,step(P,j,br,H,W,ll,debug))
    if mm<=guard:print('ERROR',br,j,H,W,flush=True)
    v.append(mm)
   assert deep<=22
   if not v:continue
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
cert(branches=[1,0],rows=range(8))

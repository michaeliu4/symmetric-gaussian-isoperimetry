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
r201={"L": [[[-1654695000, -1654695000, -1623536053, -1561006120, -1468917948, -1350356964, -1212682761, -1058466404, -900176527, -736400473, -574827361, -415668116, -261324771, -112523335, 30131218], [2160000, 2160000, 2242396, 2444712, 3321847, 2649319, 7523721, 2172413, 9582934, 5610095, 8125910, 7475305, 7649809, 7415060, 7122415], [540000, 540000, 555554, 636653, 394658, 1648000, -1488085, 3892367, -1740201, 2159139, 305026, 966432, 742245, 763751, 725132]], [[-1654695000, -1654695000, -1623533484, -1560981531, -1468300016, -1350009358, -1207849221, -1055104455, -891155511, -727242152, -563339009, -403290489, -248211192, -99105320, 43551306], [2160000, 2160000, 2234621, 2514899, 3196620, 3813013, 5598552, 6181934, 7992119, 7858073, 8795911, 8767852, 8760441, 8520327, 8159315], [540000, 540000, 563330, 613201, 528791, 1308153, -6246, 1691753, 173189, 1365052, 725204, 929560, 851553, 824023, 781150]], [[-1654695000, -1654695000, -1623536053, -1560904891, -1468022744, -1347666140, -1204913742, -1045366157, -879711908, -712194143, -546228629, -384759503, -228906408, -79574700, 62895900], [2160000, 2160000, 2242396, 2556154, 3140094, 4948109, 4820793, 8749872, 7649628, 9967277, 9752248, 10117441, 9954869, 9659915, 9199245], [540000, 540000, 555554, 598625, 732173, 258336, 1585245, -39603, 1453105, 567831, 946423, 800041, 800277, 754913, 719469]]], "R": [[[331443398, 4325770882, 8672019757, 13232225568, 17846906518, 22345432771, 26719926856, 30714724221, 34528320610, 37952089423, 41125163544, 43998252154], [78346565, 70152505, 51829378, 21559106, -4875906, -15080641, -109462643, 6920133, -77098918, -30592061, -17803129, -3429610], [7976452, 6895120, 5732643, 6577432, -531638, -11471256, 23985494, -7892171, -28177946, 21142252, -16753504, 5144456]], [[479064366, 4473449894, 8797113250, 13310748719, 17849175492, 22362976687, 26595744327, 30720693551, 34444211576, 37934763248, 41101255303, 44000746497], [89752465, 79644129, 59116956, 23237017, -17776388, -557626, -186322854, 119035464, -234292689, 60727656, -65947201, -505334], [8592650, 7392206, 4432814, 4385905, 16756799, -78018266, 190321637, -284555836, 256523170, -161054140, 52446245, -3300359]], [[691854900, 4681031700, 8968100640, 13415541990, 17888724671, 22297490354, 26571987188, 30616592908, 34399680403, 37883126410, 41082726768, 43999499299], [101191695, 88292935, 61790775, 27302854, -30350680, -21826578, -120553589, -41231717, -97821906, -44663202, -33663527, 652510], [7914159, 6921727, 5867091, 190884, 14384567, -31060206, 47874246, -45823489, 26732606, -16611175, 5385824, -2605717]]]}
cx=[240,270,300,325,350,365,380]
cz=[15,70,82,865,89,90,91,92,93];cz=[R(i,100 if i!=865 else 1000) for i in cz]
def grid(X):
 return [(l,u) for l,u in zip(X,X[1:])]
vct=[[1526,1778,1853,1887,2028,2395,2951,3405,3743,3860,3952,4017,4025],
[1802,2069,2133,2158,2274,2571,2953,3230,3457,3515,3545,3545,3392],
[2138,2406,2483,2504,2613,2882,3226,3497,3701,3744,3757,3712,3488],
[2091,2256,2288,2286,2352,2532,3203,3773,4231,4416,4582,4641,4606],
[2382,2566,2604,2612,2712,2960,3826,4448,4943,5149,5263,5325,5158],
[2310,2442,2463,2462,2547,2759,3710,4257,4706,4837,4901,4921,4523]]
dct=[[214,251,281,293,300,303,267],[258,298,331,342,348,351,318],[250,284,313,319,323,317,245]]
def make(branch):
 right=branch>=2
 n=1+t if right else t
 d=1-t if right else T.one
 B=b*b*y;a=b*y;v=b*x
 u=(x-R('.24'))/R('.14');w=20*b-2
 F=T.zero
 for i,G in enumerate(r201['R' if right else 'L']):
  for j,H in enumerate(G):
   m=len(H)-1
   F+=comb(2,i)*u**i*(1-u)**(2-i)*w**j*sum(comb(m,k)*t**k*(1-t)**(m-k)*a for k,a in enumerate(H))
 F=F/(11000000000 if right else 1000000000)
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
  hL=R('.89')*(pp(R('-.75'))+3*t**13)
  k=R('1.06')*R('.6675')**2/R('1.655')
  j=R('.3314')/R('1.845');l=R('.2765')/R('1.845')
  if branch==2:j-=l;l=0
  p0=(R('.2079')+k-j-l*R('.04661157'))*(pp(R('.155'))+3*t**13)
  p0=p0*d*d-k*(pp(R('-1.5'))-81*t**13)*d*d+j*n*n
 else:
  hL=R('1.28')-R('.155')*n-R('.235')*n*n
  p0=n*n*(R('.128')+R('.010')*n+R('.0699')*n*n)
 h=r*d*d*hL+(1-r)*(R('1.28')*d*d-R('.335')*(n*d-R('.075')*n*n))
 f=r*fL+(1-r)*(R('.32')*d+R('.67')*n)
 # P_H=.67²s+.335²(s-.075s²), so sP has d^3 denominator.
 p=r*p0*d+(1-r)*(R('.4489')*n*n*d+R('.112225')*n*n*(d-R('.075')*n))
 D=-R('.0192')+R('.08')*b-(R('1.148')+R('1.97')*b*b)*b*b+R('.223')*B
 q=n*n-d*d;de=q+v*n*d
 price=(D*de*d*d if right else n*n*(-R('.035')*q+D*v*n))
 gate=(R('.1078') if right else R('.109'))
 base=F*d**5-de*p-r*price*d
 base+=d*q*(f*f-R('.2401')*d*d)+B*(gate*d**3*q+R('.98')*d**4*(f-R('.49')*d))
 base-=R('.000056')*d**5
 base-=R('2.4')*b*n**3*d*d*(R('.93')-z)*(x*z-a)
 base-=R('.135')*d**5*(x-b)**2
 # (s-S)^2 <= (s-1+bx/2)^2+bx^2 correction for s<1
 base-=R('.003')*(n+d)*d*d*((n-d+v*d/2)**2+(T.zero if right else (d-n)*v*v/4))
 if right: base-=R('.02')*d*(n-d)**4
 plus=base.subs(z,R('.93'))
 base+=2*d**3*(f-R('.51758')*(z*n+B*d))**2
 if branch!=3: base-=R('.00019')*d**5
 else: base-=R('.00019')*d**5
 # numerator d^5 n(d-vn)(1.38-z²)
 A=(base*(d-v*n)-h*h*de)*n
 # H scaled by d², so second term correct
 P=(plus*(d-v*n)-h.subs(z,R('.93'))**2*de)*n
 return A,P,(d-v*n)*d**6,n**5*(d-v*n)*b*d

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
bb=b
def getrow(b):
 A,P,H,K=make(b)
 Z=R('1.38')-z*z
 E=(x*z-bb*y)**2
 cores=[]
 for L,U in grid(cx):
  j=cx.index(L)
  l=R(L,1000);p=R([647,670,688,705,715,725][j],1000)
  J=p*(p-l)*(R('2.4')*(p-R('.32'))**3+10*max(0,p-R('.60'))**3)
  for branch in [0,1]:
   def pk(a):
    if branch:a=a.subs(z,R('.93'))
    a=power(a)
    return tr(tr(tr(a,4,R(1,2),1),3,R(1,10),R(3,20)),2,l,R(U,1000))
   w=P if branch else A
   yield j,branch,(pk(w-K*J) if b<=1 else None),pk(w*Z),pk(H*E),pk(w),pk(H)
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
 return zr(R('.15'),R('.93'),6)
def proof(branches=(0,1,2,3)):
 bd=[R(i,1000) for i in (880,950,980,1000,1030,1100,1200,1300,1400,1450,1500,1550,1600,1700)]
 for br in branches:
  for j,sh,K,W,E,W2,H in getrow(br):
   rec=[]
   if br==0:rec=[step(br,R(0),R('.7'),K)]
   if br==1:rec=[step(br,R('.7'),R('.88'),K)]
   for i,(ll,rr) in enumerate(grid(bd)):
    lo=max([0,R('.70'),1,R('1.025')][br],ll)
    hi=min([R('.7'),1,R('1.025'),R('1.70')][br],rr)
    if lo>=hi:continue
    A=lin(W,E,vct[j][i])
    res=step(br,lo,hi,A)
    if j>=3 and i>=6:res=min(res,step(br,lo,hi,lin(W2,H,dct[j-3][i-6])))
    rec.append(res)
   print(br,j,sh,'%.8g'%min(rec),' '.join('%.5g'%v for v in rec if v<0),flush=True)
proof()

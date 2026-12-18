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
r201={"L": [[[-1654695000, -1654695000, -1623534758, -1561050572, -1469039043, -1351369382, -1213566827, -1062272067, -903606576, -741907666, -580697300, -422270536, -268236111, -119592568, 23073333], [2160000, 2160000, 2238510, 2478548, 2943474, 3653116, 4506755, 5347235, 6013749, 6510913, 6815807, 6918704, 6886517, 6721915, 6462080], [540000, 540000, 559440, 597794, 655754, 708079, 791304, 806083, 868827, 866730, 855496, 859719, 828535, 801803, 768189]], [[-1654695000, -1654695000, -1623534757, -1561034163, -1468939109, -1351041945, -1212811718, -1060912275, -901716852, -739501586, -577922375, -419214381, -265015160, -116295574, 26370260], [2160000, 2160000, 2238506, 2486572, 2978025, 3726587, 4667075, 5534834, 6328343, 6795578, 7158058, 7267652, 7230466, 7056631, 6778958], [540000, 540000, 559444, 598148, 653458, 719564, 766537, 850587, 819229, 888202, 861960, 848851, 829838, 799273, 765609]], [[-1654695000, -1654695000, -1623534759, -1561017722, -1468832590, -1350678519, -1211960039, -1059340418, -899500725, -736718810, -574681498, -415671353, -261280639, -112479464, 30181471], [2160000, 2160000, 2238515, 2494715, 3011346, 3807906, 4808934, 5780138, 6559368, 7156145, 7472831, 7622678, 7572964, 7387116, 7090212], [540000, 540000, 559437, 598225, 653649, 718504, 773782, 832953, 858587, 857653, 873662, 845543, 827130, 796081, 761759]]], "R": [[[253806663, 4248451891, 8606866346, 13191613416, 17834523293, 22378321596, 26718992875, 30778278729, 34535793576, 37981816718, 41130524932, 43999987997], [71082880, 63807500, 48024563, 24127081, -5040191, -27071554, -46167589, -43225881, -47523201, -31562902, -18383405, 4013], [8450079, 7508887, 6053026, 3962258, 3211042, -2667372, 3279547, -7226575, 1237086, -3415723, -1129665, -5741]], [[290072860, 4284716212, 8637608982, 13210699326, 17838817050, 22368418497, 26707886641, 30761936352, 34523258753, 37973172016, 41125854924, 43999989000], [74568538, 66793694, 49967927, 24207700, -5359726, -32530946, -45603839, -52662728, -46174917, -36124834, -19503355, 78], [8421699, 7479107, 5934913, 4244529, 1391951, 1876037, -3763617, 280472, -3828287, -1584832, -1246529, -1032]], [[331996181, 4326502361, 8672914882, 13232791967, 17843257835, 22361959895, 26689407477, 30749659927, 34507347276, 37964038461, 41120838316, 43999989000], [77992332, 69679020, 51704508, 24534576, -7655385, -33619983, -51536679, -54264707, -51004044, -38063885, -20860775, -318], [8379349, 7418333, 5925748, 3969381, 2731895, -1752968, 1754670, -4877425, -821363, -2540355, -1162888, -1379]]]}
cx=[200,220,240]
cz=[15,70,82,865,89,90,91,92,93];cz=[R(i,100 if i!=865 else 1000) for i in cz]
def grid(X):
 return [(l,u) for l,u in zip(X,X[1:])]
vct=[[714,853,897,916,1054,1467,2191,2899,3607,3892,4144,4377,4549],
[1089,1299,1358,1375,1504,1890,2518,3122,3642,3858,3998,4114,4180]]
def make(branch):
 right=branch>=2
 n=1+t if right else t
 d=1-t if right else T.one
 B=b*b*y;a=b*y;v=b*x
 u=(x-R('.20'))/R('.04');w=20*b-2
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
 D=R('.08')*(b-x)-(R('1.148')+R('1.97')*b*b)*b*b+R('.223')*B
 q=n*n-d*d;de=q+v*n*d
 price=(D*de*d*d if right else n*n*((R('.08')*(b-x)-R('1.14')*b*b)*q+D*v*n))
 gate=(R('.1078') if right else R('.109'))
 base=F*d**5-de*p-r*price*d
 base+=d*q*(f*f-R('.2401')*d*d)+B*(gate*d**3*q+R('.98')*d**4*(f-R('.49')*d))
 base+=R('.22')*B**2*d**4*(R('.977')*d-f)-R('.000001')*d**5
 base-=R('2.4')*b*n**3*d*d*(R('.93')-z)*(x*z-a)
 base-=R('.135')*d**5*(x-b)**2
 # (s-S)^2 <= (s-1+bx/2)^2+bx^2 correction for s<1
 base-=R('.003')*(n+d)*d*d*((n-d+v*d/2)**2+(T.zero if right else (d-n)*v*v/4))
 if right: base-=R('.02')*d*(n-d)**4
 plus=base.subs(z,R('.93'))
 base+=2*d**3*(f-mu*(z*n+B*d))**2
 if branch!=3: base-=eps*d**5
 else: base-=eps*d**5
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
  l=R(L,1000);p=R([604,622][j],1000)
  J=p*(p-l)*(R('2.4')*(p-R('.32'))**3+10*max(0,p-R('.60'))**3)
  for branch in [0,1]:
   def pk(a):
    if branch:a=a.subs(z,R('.93'))
    a=power(a)
    return tr(tr(tr(a,4,ya,yb),3,R(1,10),R(3,20)),2,l,R(U,1000))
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
for ya,yb,mu,eps in [(R('.5'),R('.8'),R('.51758'),R('.00019')),(R('.8'),R('.9'),R('.51530'),R('.000110')),(R('.9'),R('1'),R('.50801'),R('.0000001'))]:
 print(ya,yb,mu,eps,flush=True)
 proof()

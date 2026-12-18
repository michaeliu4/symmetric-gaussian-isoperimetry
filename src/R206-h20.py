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
r201={"L": [[[-1654695000, -1654695000, -1623534768, -1560905692, -1468002705, -1347677545, -1204866196, -1045362102, -879679865, -712149087, -546179607, -384745190, -228889394, -79563114, 62902282], [2160000, 2160000, 2234933, 2596191, 3008435, 5054081, 4436912, 9465327, 6789414, 10459256, 9474785, 10135264, 9909864, 9613003, 9153481], [540000, 540000, 563017, 543850, 955819, -153823, 2536599, -1498837, 2981624, -329075, 1378657, 732653, 846221, 791997, 760076]], [[-1654695000, -1654695000, -1623536509, -1560838223, -1467730345, -1345896689, -1201965135, -1037261630, -870106389, -698836809, -531648326, -368752204, -212298109, -62777172, 79522162], [2160000, 2160000, 2239424, 2571531, 3390089, 4307686, 7104948, 7178522, 10454547, 10043598, 11101137, 11132314, 10946119, 10588911, 10043721], [540000, 540000, 559990, 591333, 647575, 1097724, -255523, 2502955, -649215, 1727365, 531537, 872043, 786055, 748790, 705587]], [[-1654695000, -1654695000, -1623535390, -1560798221, -1467267469, -1343877386, -1198370117, -1025785184, -856091902, -681664434, -512198590, -348315981, -191350344, -41890772, 99959912], [2160000, 2160000, 2237421, 2611009, 3396499, 5051316, 6451597, 9760154, 10174789, 11773012, 11991248, 12134258, 11896938, 11418081, 10775647], [540000, 540000, 559949, 594162, 676935, 663749, 932952, 691734, 1066981, 740085, 909347, 806492, 776469, 738321, 699449]]], "R": [[[691925102, 4680956190, 8968321039, 13414552293, 17884821571, 22309645450, 26558385866, 30622737916, 34402353141, 37879837414, 41082037854, 43997558951], [100688291, 87821675, 61270712, 29031526, -23356297, -63800401, -72496707, -51400330, -130751665, -18033190, -52141695, 7224146], [8360836, 7467048, 6226711, -771118, 12296003, -5194618, 25838954, -67613536, 83845598, -55979156, 26541256, -7224146]], [[874743782, 4859125134, 9113899293, 13510395612, 17893359116, 22297213475, 26495720117, 30568380620, 34331261818, 37854775045, 41058336462, 43998378453], [110480931, 95215611, 66100014, 16261945, -6176857, -68858297, -105571911, -83942351, -58193981, -97571646, -19806320, -6551984], [7761457, 6551773, 4472204, 3448108, 3047565, -23209994, 40404373, -2430128, -59231796, 63190727, -27873273, 10548578]], [[1099559032, 5071378184, 9283233384, 13605408277, 17940236457, 22238004520, 26447000712, 30492929136, 34269828293, 37809111824, 41034747013, 43999812724], [118532117, 100543965, 66884549, 17813550, -25594953, -78877930, -61403066, -149664768, -57756801, -92666237, -27676594, -4507556], [7693939, 6605523, 5112119, 6628770, 9736, 13357034, -30405650, 29095754, -16027966, 4080328, -2960610, 2253785]]]}
cx=[380,400,425,450,475,488,500]
cz=[15,70,82,865,89,90,91,92,93];cz=[R(i,100 if i!=865 else 1000) for i in cz]
def grid(X):
 return [(l,u) for l,u in zip(X,X[1:])]
vct=[[2774,3242,3557,3820,4476,5449,6297,6793,7137,7114,7014,6860,6650,6381,6051,5656,5180,4633,4012],[3090,3609,3953,4239,4929,5910,6544,7019,7276,7206,7076,6889,6642,6333,5958,5515,5000,4411,3744],[3104,3597,3910,4179,4829,5612,6136,6514,6619,6502,6331,6101,5809,5454,5030,4536,3969,3140,2126],[3414,3941,4283,4560,5222,5916,6422,6767,6824,6695,6508,6260,5948,5569,5119,4446,3555,2557,1448],[3439,3937,4259,4527,5123,5769,6296,6592,6677,6553,6371,6129,5737,5192,4560,3749,2807,1755,479],[3435,3910,4218,4478,4991,5593,6074,6344,6373,6255,6063,5748,5249,4667,3957,3074,2083,922,-449]]
def make(branch):
 right=branch>=2
 n=1+t if right else t
 d=1-t if right else T.one
 B=b*b*y;a=b*y;v=b*x
 u=(x-R('.38'))/R('.12');w=20*b-2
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
 if branch>=3:fL+=R('.35')*(n-R('1.025')*d)
 if right:
  hL=R('.89')*(pp(R('-.75'))+4*t**13)
  k=R('1.06')*R('.6675')**2/R('1.655')
  j=R('.3314')/R('1.845');l=R('.2765')/R('1.845')
  if branch==2:j-=l;l=0
  p0=(R('.2079')+k-j-l*R('.04661157'))*(pp(R('.155'))+4*t**13)
  p0=p0*d*d-k*(pp(R('-1.5'))-84*t**13)*d*d+j*n*n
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
 base-=R('.000085')*d**5
 base-=R('2.4')*b*n**3*d*d*(R('.93')-z)*(x*z-a)
 if branch==4:base-=(17*(x-R('.45'))+R('1.9')*(1-y))*(R('.8511')+R('.794')*(R('.5')-x)-R('.108')*(1-y)-z)*d**5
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
  l=R(L,1000);p=R([737,752,767,781,788,794][j],1000)
  J=R('.0522')
  if b==4 and j<3:continue
  for branch in ([0] if b==4 else [0,1,2]):
   def pk(a):
    if branch==1:a=a.subs(z,R('.93'))
    if branch==2:a=a.subs(z,R('.15'))
    a=power(a)
    return tr(tr(tr(a,4,R(1,2),1),3,R(1,10),R(3,20)),2,l,R(U,1000))
   w=P if branch==1 else A
   yield j,branch,(pk(w-K*J) if b<=1 else None),pk(w*Z),pk(H*E if branch!=2 else T.one),pk(w),pk(H)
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
 return zr(R('.15'),R('.93'),5)
def proof(branches=(4,3,2,1,0)):
 bd=[R(i,1000) for i in (880,950,1000,1030,1100,1200,1300,1400,1500,1550,1600,1650,1700,1750,1800,1850,1900,1950,2000,2050)]
 for br in branches:
  for j,sh,K,W,E,W2,H in getrow(br):
   rec=[]
   if br==0:rec=[step(br,R(0),R('.7'),K)]
   if br==1:rec=[step(br,R('.7'),R('.88'),K)]
   for i,(ll,rr) in enumerate(grid(bd)):
    lo=max([0,R('.70'),1,R('1.025'),R('1.40')][br],ll)
    hi=min([R('.7'),1,R('1.025'),R('2.05'),R('2.05')][br],rr)
    if lo>=hi or (br==3 and lo>=R("1.4") and j>=3 and sh<2):continue
    A=lin(W,E,vct[j][i]) if sh!=2 else W2
    if vct[j][i]<0:A=lin(W2,H,-68)
    res=step(br,lo,hi,A)
    if res<=0:print('FAIL',br,j,sh,ll,rr,res,flush=True)
    rec.append(res)
   print(br,j,sh,'%.8g'%min(rec),' '.join('%.5g'%v for v in rec if v<0),flush=True)
proof()

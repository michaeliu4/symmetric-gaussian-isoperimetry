# T178 exact audit. Requires sympy and numpy.
from sympy.polys.rings import ring
from sympy import QQ
from math import comb,lcm
from functools import lru_cache
import numpy as np
from itertools import product
from fractions import Fraction as F
R,w=ring("w",QQ)
o=R(1)
def q(a):return QQ(F(str(a)).numerator,F(str(a)).denominator)
def row(*a):return tuple(map(q,a))
def polys(f):return R(f)
def raw(f):
 f=R(f);d=lcm(*(int(x.denominator) for x in f.values()))
 return d,[(i[0],int(d*c)) for i,c in f.items()]
@lru_cache(None)
def M(u,v,n):
 # coefficients of binomial homography of w^i
 d=lcm(int(u.denominator),int(v.denominator));l=int(u*d);r=int(v*d)
 P=[comb(n,k) for k in range(n+1)]
 L=[P]
 for i in range(n):
  B=[l*P[0]]
  for k in range(1,n+1):B.append(l*P[k]+r*P[k-1]-B[-1])
  P=B;L.append(P)
 return d**n,[[u*d**(n-i) for u in r] for i,r in enumerate(L)]

def controls(f,u,v,n):
 f=R(f);assert f.degree()<=n
 d,cc=raw(f)
 U,Mx=M(u,v,n);p=[0]*(n+1)
 for i,c in cc:
  for j,r in enumerate(Mx[i]):p[j]+=r*c
 return [QQ(x,int(comb(n,j)*d*U)) for j,x in enumerate(p)]

br=row(1,1.015,1.03,1.06,1.08,1.11,1.14,1.18,1.23,1.29,1.32,1.36,1.44,1.55,1.72,1.91,2.1,2.65,5)
bl=row(0,.2,.33,.50,.60,.70,.72,.73,.76,.77,.80,.84,.87,.90,.94,.966,.985,1)
un=row(0,10,10,10,6.45,5.30,5.32,4.87,3.21,1.49,.30,.09,0)
vn=row(0,5.31,5.09,6.16,4.07,3.46,4.08,4.04,2.74,1.11,.03,-.02,0)
bs=row(0,.2,.33,.50,.60,.70,.73,.76,.80,.84,.87,.90,.94)
bn=row(0,.60,1,1.06,1.11,1.18,1.23,1.29,1.36,1.44,99)
nn=row(0,.444,.984,1.032,1.054,1.079,1.130,1.175,1.208,1.225,1.225)
bo=row(0,.33,.70,.76,.84,.90)
oo=row(0,.001,-.0023,-.00090,-.00006,0)
def pl(xs,ys,s): 
 for l,h,v,z in zip(xs,xs[1:],ys,ys[1:]):
  if l<=s<h:return (z-v)/(h-l),v-l*(z-v)/(h-l)
 return q(0),ys[-1]
def wlo(s):
 if s==1:return q(1)
 l,r=0,10**7
 while r-l>1:
  m=(l+r)//2
  if s*m**10<=10**70:l=m
  else:r=m
 assert s*l**10<=10**70<=s*r**10
 return QQ(l,10**7)
def polys(lo,hi,H):
 left=lo<1
 af,bf=pl(bn,nn,lo)
 alpha=q(.89)
 if left:
  fu,ua=pl(bs,un,lo);fv,va=pl(bs,vn,lo);fo,oa=pl(bo,oo,lo)
  hl=-q(.155)-q(.47)*w-fu/1000;hh=-q(.35)*(1-q(.25)*w)
  fl=q(.22)-(q(.12)/q(.70) if lo<q(.70) else q(0));fh=q(.67)
  fd=(fl-fh)*w-(0 if lo<q(.70) else q(.12));hd=(q(.195)-fu/1000)*w-q(.27875)*w**2-ua/1000
  Y=(q(.128)-q(.024)*w+q(.1039)*w*w+fv/1000+fo)*w+va/1000+oa
  y=fh**2+q(.35)**2*(1-q(.125)*w); ps=Y.diff(w)
  nu=af*w+bf; nup=af*w; v=o
  d=o if lo==0 else w*w
  def m(x,j=0,l=0):
   return (R(x)*d*w**l).exquo(w**j)
  phi=o if hi<=q(.72) else (4*(q(.90)-w) if hi<=q(.90) else 0*o)
  aux=m(phi,int(hi>q(.72)))
 else:
  fl=q(.22) if lo<q(1.015) else q(.57) if lo<q(1.18) else q(.65)
  fh=q(.67) if lo<q(1.18) else q(.735)
  hl=-q(.623)*w**17
  dfd=q(.12)+(min(fl,q(.57))-q(.22))*q(1.015)+max(0,fl-q(.57))*q(1.18)-(fh-q(.67))*q(1.18)
  fd=fl-fh-dfd*w**10
  ex=int(lo<q(2.65))
  zc=(fh**2-q(.67)**2)*q(1.18)
  if ex:
   hh=-q(.35)*(w**10-q(.25));hd=alpha*w**27-q(1.28)*w**20+q(.35)*(w**10-q(.125))
   y=fh**2*w**10-zc*w**20+q(.35)**2*(w**10-q(.125))
  else:
   hh=0*o; e=q(2.65)*(1-q(.125)*q(2.65))
   hd=alpha*w**17-(q(1.28)-q(.35)*e)*w**10
   y=fh**2+(q(.35)**2*e-zc)*w**10
  d=w**(30*ex)
  def m(x,j=0,l=0):
   return (R(x)*d).exquo(w**(10*(j+l)))
  aux=0*o
  v=w**20;nu=af+bf*w**10;nup=o*af
 ui=int(not left)
 for top in ([1] if left else [0,1]):
  if not left:
   W=w**18*(1-q(.20)*(1-w)-(0 if top else q(.8))*(1-w)**2)
   cp=q(1.06)*q(.623)**2/q(1.58)
   b0=(fl**2+q(.0065))/q(1.82)
   bt=1-alpha**2+cp-b0-(min(fl,q(.57))**2-q(.22)**2)*((q(1.0274677) if top else q(1.0274678))-1)/q(1.82)-max(0,fl**2-q(.57)**2)*((q(1.3515286) if top else q(1.3515287))-1)/q(1.82)
   assert bt>0
   Y=b0+bt*W-cp*w**34; ps=q(1.06)*hl**2+fl**2+q(.0065)-q(.82)*Y
  denf=int(left);denh=1 if left else ex
  denH=0 if left else ex
  yy=m(y,denH);yc=m(Y,denf);fc=m(fd,denf)

  raw=[d,m(ps-fl**2-hl**2),yc,m(hl**2,0,1),m(v),m(nu,ui),m(nup,ui)]
  if lo<q(1.14):
   def ms(x,j):return m(x,0,j)
   t1=min(hi,q(1.14))
   k0=1 if left else QQ(57,7)
   k1=0 if left else -QQ(50,7)
   for fv0 in row(.018,.053):
    if not left:fv0+=q(.006)
    fc0,fc1=(fv0-q(.094),q(.1)) if q(.94)<=lo<1 else (fv0*k0,fv0*k1)
    sc=ms(fc0,1)+ms(fc1,2)
    sn=ms(fc1,2)
    C=(ms(fc0,0)+ms(fc1,1)-ms(fc0,2)-ms(fc1,3))
    L=(ms(2*fc0,2)+ms(3*fc1,3)-ms(fc1,1))
    raw.extend([C,sc,sn,L])
   raw.extend([ms(k0,1)+ms(k1,2),ms(k0,2)-ms(k0,0)+ms(k1,3)-ms(k1,1)])
  else: raw.extend([0*o]*10)
  yield raw
def allrad():
 for lo,hi in list(zip(bl,bl[1:]))+list(zip(br,br[1:]+(q(100),))):
  L=[]
  u,v=(lo,hi) if lo<1 else (wlo(hi) if hi<100 else q(0),wlo(lo)+(QQ(1,10**7) if lo>1 else 0))
  for P in polys(lo,hi,q(0)):
   n=max(f.degree() for f in P)
   V=np.array([controls(f,u,v,n) for f in P],object)
   assert min(V[0])>0
   L.append(V[1:]/V[0])
  n=len(L[0][0])-1
  step=(n+1)//2 if q(.84)<=lo<q(1.18) else n
  step=max(1,step)
  for i in range(0,n,step):
   j=min(n,i+step)
   # convex hull of endpoints padded by residual over all intermediate controls
   A=L[0][:,i];B=L[0][:,j]
   deltas=np.hstack([G[:,i:j+1] for G in L])-np.tile(np.array([(A*(j-k)+B*(k-i))/(j-i) for k in range(i,j+1)],object).T,(1,len(L)))
   def dn(x):return int(x.numerator)*10**9//int(x.denominator)
   for X in (A,B):
    yield [float(lo),float(hi)]+[u for l,h in zip(X+deltas.min(axis=1),X+deltas.max(axis=1)) for u in (dn(l),dn(h)+1)]
for qa,l,h in [(1.015,1.0274677,1.0274678),(1.18,1.3515286,1.3515287)]:assert q(l)**50<q(qa)**91<q(h)**50
for V in allrad():print(*V)

# R261 exact audit. Requires sympy and numpy.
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

def beta(tl,th,kp,top,zz):
 z=q(.25)+zz*w;g=q(.18)+q(.40)*w+q(.30)*w**4
 r=(1+g*(1-w))*w*w
 dr=r.diff(w)/zz
 om=q(2.4)*z*(zz+q(.25)-z)
 et=q(.2)*r*(1-r)*(1-q(.4)*r**5)
 E=q(.24)*r+q(.027)*kp*w
 D=zz-q(.495)
 X=D*(q(.65)-3*D)/q(.03) if tl>0 else 0
 W=kp**2*((q(0)+0)*w*w+top*w*(1-w)+X*w)
 T=top*kp*(2*w-1)
 B=[r,om,r*(1-r),dr,dr*r,dr**2,et,et.diff(w)/zz,E,W,T]
 return np.array([controls(f,tl,th,50) for f in B],object)
def line(s,x,y,left):
 for l,r,a,b in zip(x,x[1:],y,y[1:]):
  if q(l)<=left<q(r):
   return q(a)+(s-q(l))*(q(b)-q(a))/(q(r)-q(l)),(q(b)-q(a))/(q(r)-q(l))
 return q(y[-1])*o,q(0)
X0=[0,.20,.33,.50,.60,.70,.73,.76,.80,.84,.87,.90,.94]
Ua=[0,10,10,10,6.45,5.30,5.32,4.87,3.21,1.49,.30,.09,0]
Va=[0,5.31,5.09,6.16,4.07,3.46,4.08,4.04,2.74,1.11,.03,-.02,0]
O0=[0,.33,.70,.76,.84,.90];Oa=[0,.001,-.0023,-.0009,-.00006,0]
N0=[0,.6,1,1.06,1.11,1.18,1.23,1.29,1.36,1.44];Na=[0,.444,.984,1.032,1.054,1.079,1.130,1.175,1.208,1.225]
def cuts():
 a=sorted(set(X0+N0+[1.015,2.1,2.65]))
 for l,r in zip(a,a[1:]):yield q(l),q(r)
 yield q(2.65),None

def fixed(t):
 n=10**9
 if t is None:return q(0),q(0)
 k=int(n*float(t)**(-.1))
 while QQ(k,n)**10*t>1:k-=1
 while QQ(k+1,n)**10*t<=1:k+=1
 return QQ(k,n),QQ(k+1,n)

@lru_cache(None)
def radial(l,r,dd,upper):
 # construct list V components with common multiplier for tensor lift
 if l<1:
  s=w
  U,du=line(s,X0,Ua,l);V,dv=line(s,X0,Va,l);O,do=line(s,O0,Oa,l);nu,_=line(s,N0,Na,l)
  hl=-q(.155)-q(.47)*s-du/1000;hh=-q(.35)*(1-s/4)
  fl=q(.22)-(q(.12)/q(.7) if l<q(.7) else q(0));fh=q(.67)
  df=(fl-fh)*s-(0 if l<q(.7) else q(.12))
  dh=q(.195)*s-q(.27875)*s*s-U/1000
  Y=s*(q(.128)-q(.024)*s+q(.1039)*s*s+dd)+O+V/1000
  y=s*(fh**2+q(.35)**2*(1-q(.125)*s))
  pl=q(.128)-q(.048)*s+q(.3117)*s*s+dd+do+dv/1000
  if l==0:
   df=df.exquo(s);dh=dh.exquo(s);Y=Y.exquo(s);y=y.exquo(s)
  den=o if l==0 else s
  mul=den**2; v=o; omega=1
  m0=o;m1=1-q(.246)*s
  left,right=l,r
 else:
  up=w**10
  left=fixed(r)[0];right=fixed(l)[1]
  hl=-q(.623)*w**17
  fl=q(.22) if l<q(1.015) else (q(.57) if l<q(1.18) else q(.65))
  fh=q(.67) if l<q(1.18) else q(.735)
  df=(fl-fh)+(q(.27)-q(.39)-(min(fl,q(.57))-q(.22))*q(1.015)-(max(0,fl-q(.57))-max(0,fh-q(.67)))*q(1.18))*up
  y=fh**2-(fh**2-q(.67)**2)*q(1.18)*up
  v=up;omega=0
  if l<q(2.65):
   hh=-q(.35)*(up-q(.25))
   dh=q(.89)*w**27-q(1.28)*up**2+q(.35)*(up-q(.125))
   y=up*y+q(.35)**2*(up-q(.125))
   nn,_=line(o,N0,Na,l)
   # nu = intercept + slope*s, here times up
   n0,n1=line(w,N0,Na,l);nu=n0.get((0,),q(0))*up+n1
   den=up; mul=up**2
  else:
   hh=0*o
   dh=q(.89)*w**17-q(.659734375)*up
   y=y+q(.35)**2*q(1.7721875)*up
   nu=q(1.225)*o
   den=o;mul=o
  W=w**18*(1-q(.20)*(1-w)-(0 if upper else q(.8))*(1-w)**2)
  cp=q(1.06)*q(.623)**2/q(1.58)
  b0=(fl**2+q(.0065))/q(1.82)
  c=q(.2079)+cp-b0
  for gate,de,lo,hi in [(1.015,.2765,1.0274677,1.0274678),(1.18,.0976,1.3515286,1.3515287)]:
   assert q(lo)**50<q(gate)**91<q(hi)**50
   if l>=q(gate):c-=q(de)*((q(lo) if upper else q(hi))-1)/q(1.82)
  assert c>0
  Y=b0+c*W-cp*w**34
  pl=q(1.06)*hl**2+fl**2+q(.0065)-q(.82)*Y-dd*w**20
  Y=(Y+dd*w**20)*den
  df*=den
  if l<q(2.1):m0=up;m1=up-q(.246)
  else:m0=up+q(.246)/(1-q(.246)*q(2.1));m1=up
 # hH'=hh/den, dh=(HL-HH)/s times den; similarly df,Y,y,nu divided by den
 m0=m1+q(.696)*(m0-m1)
 P=[
  (pl-fl**2)*mul*m1-hl**2*mul*m0,
  (fl-fh)**2*mul*m1+(hl*den-hh)**2*m0,
  (Y-y-2*fh*df)*den*m1-2*hh*dh*m0,
  -2*(fl-fh)*df*den*m1-2*(hl*den-hh)*dh*m0,
  df**2*m1+dh**2*m0,
  Y*den*m1,y*den*m1,v*mul*m1,nu*den*m1,mul*m1]
 if r==None:P=[a.exquo(w**10) for a in P]
 degree=max(f.degree() for f in P)
 B=np.array([controls(f,left,right,degree) for f in P],object)
 assert min(B[-1])>0
 return B[:-1]/B[-1]
N=10**8
def fx(v):
 assert max(abs(a) for a in v.flat)<9
 return np.array([int(t.numerator)*N//int(t.denominator) for t in v.flat],dtype=np.int64).reshape(v.shape)
def mul(a,b):
 assert np.max(abs(a))<20*N and np.max(abs(b))<20*N
 return a*b//N

def check(l,h,v,rr,Q):
 a,p,b,y,c,Y,Z,w,nu=fx(v)[:,None,:]
 lift=int(kk==0)
 Bump=1 if l>=q(1.18) else 0
 A=mul(r,a)+mul(r2,p)-(eta if l<1 else 0)-mul(r,11*N//1000)*lift-20200*N//1000000*Bump
 L=abs(mul(dr,b)+mul(dr2,y)-mul(etad,w))+mul(dr,22*N//1000)*lift+27*N//1000*Bump
 C=int(fz*N)-mul(dr3,c)-mul(dr3,9*N//1000)*lift
 T0,d0,k0,v0,ome=row(*rr);Q=q(Q)
 Jself=q(1.448) if l<1 or l>=q(1.44) else q(1.51)
 Joff=q(.58) if l<1 else q(.90)
 A=A+mul(nu,int((ome*(Jself-Joff)+Joff*Q)*N))
 H=int(-q(.015)*N*(tl>0))+mul(r,Y)+mul(N-r,Z)-mul(eta,w)+om-(35+8*lift)*N//1000-mul(r,4*N//1000)*lift-mul(nu,int(Q*N))
 aa=np.minimum(A,0)+mul(H,int(k0*N))-mul(E,int(v0*N))-mul(W,int((v0**2)*N))-300
 ll=L+mul(abs(T),int(v0*N))+300
 cc=C-300
 assert cc.min()>N//10 and H.min()>N//5
 assert max(np.max(abs(a)) for a in [aa,ll,cc])<8*N
 return (4*mul(cc,aa)-mul(ll,ll)-1).min()

from math import sqrt
for ua,ub,tx,kk,topb in [(0,0,.575,0,.728),(0,.25,.592,.935,.728),(.25,.50,.625,.841,.721),(.50,.75,.66,.734,.713),(.75,1,.696,.609,.705)]:
 for active in (False,True):
  tl=q(.68 if active else 0)
  th=q(topb if active else .695)
  top=q(2.4)+q(.65)*(1-q(ua)) if active else q(2.4)
  fz=q(2.4)+q(.46)*(1-q(ub)) if active else q(2.4)
  r,om,r2,dr,dr2,dr3,eta,etad,E,W,T=fx(beta(tl,th,q(kk),top,q(.68)+q(.03)*q(ua)))[:,:,None]
  assert q(topb)*(q(.68)+q(.03)*q(ua))>=q(.495)
  assert q(kk)==0 or q(kk)**2>=(q(.09)/q(.13))**2*(q(1.35)**2-q(1.40)*q(ua))
  Qx=q(tx)**3+q(.11)*(1-q(tx)**2)**2/(q(.745)-q(.11)*q(tx))
  xi=(Qx-q(.25))/q(.13)
  assert xi>=1 or xi*(q(1.35)-q(.35)*xi)>=q(ub)
  cases=[]
  for ll,hh,omg in [(0,.60,0),(.60,.65,.046),(.65,.696,.071)]:
   if tx<=ll:continue
   tt=min(tx,hh)
   k0=int(1000*2*(1-tt**2)/(1+2*tt**2))/1000
   v0=(int(k0**.5*tx*500)+1)/1000
   assert q(k0)*(1+2*q(tt)**2)<=2*(1-q(tt)**2) and q(v0)**2>=q(k0)*q(tx)**2/4
   cases.append((tt,0,k0,v0,omg))
  ans=min((check(l,h,radial(l,h,d,u),rr,Q),rr[0],Q,float(l)) for l,h in cuts() for rr in cases for Q in (rr[-1],.126) for d in [q(-.075),q(-.03)] for u in ([0] if l<1 else [0,1]))
  assert ans[0]>0
  print(ua,active,ans,flush=True)

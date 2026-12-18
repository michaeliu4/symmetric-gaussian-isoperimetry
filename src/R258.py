# R258 exact audit. Requires sympy and numpy.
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

def beta():
 z=q(.25)+q(.71)*w
 G=q(.18)+q(.40)*w+q(.30)*w**4
 rr=1+G*(1-w);r=rr*w*w; dr=r.diff(w)/q(.71)
 om=q(2.4)*z*(q(.96)-z)
 et=q(.2)*r*(1-r)*(1-q(.4)*r**5)
 B=[r,om,rr,rr*(1-r),dr.exquo(w),dr.exquo(w)*r,dr**2,et,et.diff(w).exquo(w)/q(.71),et.exquo(w*w)]
 return np.array([controls(f,q(0),q(.212),50) for f in B],object)
gam=q(1.3);kap=q(.715)
z=q(.25)+q(.71)*w;t=o-(z-q(.246))**2/q(2.66)
test=3*(1-gam*w*(z+q(.492)*t)/6)**2+(1+2*t*t)*(gam*w*z-1-gam**2*w*w*q(1.452)/12-kap*w*w)
assert min(controls(test,q(0),q(.212),8))>q(.000024)
print("Gram",float(min(controls(test,q(0),q(.212),8))))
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
r,om,rr,r2,dr,dr2,dr3,eta,etad,ea=fx(beta())[:,:,None]
def check(l,h,v):
 a,p,b,y,c,Y,Z,w,nu=fx(v)[:,None,:]
 A=mul(rr,a)+mul(r2,p)-(ea if l<1 else 0)
 L=mul(dr,b)+mul(dr2,y)-mul(etad,w)
 C=24*N//10-mul(dr3,c)
 H=mul(r,Y)+mul(N-r,Z)-mul(eta,w)+om-35*N//1000
 assert C.min()>1.7*N and H.min()>.30*N
 def sig(g):
  gg=g-80
  aa=A+mul(gg,715*N//1000)-100
  ll=abs(L+mul(g,13*N//10))+150
  cc=C-50
  assert max(np.max(abs(a)) for a in [aa,ll,cc])<8*N
  return (4*mul(cc,aa)-mul(ll,ll)-1).min()
 h1=H-mul(nu,40*N//100 if l<1 else 36*N//100)
 assert h1.min()>.30*N
 return min(sig(H),sig(h1))
for l,h in cuts():
 ans=min(check(l,h,radial(l,h,d,u)) for d in [q(-.075),q(-.05394)] for u in ([0] if l<1 else [0,1]))
 assert ans>21494000
 print(float(l),ans/N,flush=True)

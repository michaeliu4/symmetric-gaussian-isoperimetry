# Exact T147 audit. Requires sympy.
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
# data [y,yy,nu,v,v²,A1,A2,L1,L2,C] all affine d
# mixed A=A1+(1-r)A2; L=L1+rL2
stages=[(0,.7),(.7,.95),(.95,1),(.993845,1),(.911292,.993846),(.795270,.911293),(.707106,.795271),(0,.707107)]
def polys(i,H):
 a,h,j,j2,k,n,c,e=row(.89,.67,.22,.57,.0065,.845,.335,.075)
 if i<=2:
  HL=-q(.155)-q(.47)*w;HH=-c*(1-2*e*w)
  FL=j-(q(.05)/q(.7) if i==0 else 0);Fh=h
  FD=o*(FL-h) if i==0 else (j-h)*w-q(.05)*w**0 # multiply FD by w in stages 1,2
  HD=c*(1-e*w)-q(.155)-q(.235)*w
  Y=q(.128)+q(.010)*w+q(.0699)*w*w
  y=h*h+c*c*(1-e*w)
  ps=q(.128)+q(.02)*w+q(.2097)*w*w
  nu=w if i<=1 else q(.95)*o
  v=o
  d=o if i==0 else w*w
  def mul(x,i1=0,i2=0):
   return (R(x)*d*w**i1).exquo((w**i2) if i!=0 else o)
 else:
  FL=j if i==3 else j2
  HL=-q(.75)*a*w**7;Fh=h
  FD=FL-h-(q(.05)+(FL-j)*q(1.025))*w**4
  if i<=5:
   HH=-c*(w**4-2*e)
   HD=a*w**11-q(1.28)*w**8+c*(w**4-e)
   y=h*h*w**4+c*c*(w**4-e)
   d=w**12
  else:
   HH=0*o
   HD=a*w**7-(q(1.28)-c*q(2.5)*(1-e*q(2.5)))*w**4
   y=h*h+c*c*q(2.5)*(1-e*q(2.5))*w**4
   d=o
  nu=q(.95)*o; v=w**8
  def mul(x,i1=0,i2=0):
   return (R(x)*d).exquo(w**(4*(i1+(i2 if i<=5 else 0))))
 for top in ([True] if i<=2 else [False,True]):
  if i>2:
   W=w**7*(1-q(.38)*(1-w)-(0 if top else q(.62))*(1-w)**2)
   cp=q(1.06)*(q(.75)*a)**2/(q(2.5)-n)
   b0=(FL**2+k)/(1+n)
   delay=(FL**2-j**2)*((q(1.046611) if top else q(1.046612))-1)/(1+n)
   Y=b0+(1-a*a+cp-b0-delay)*W-cp*w**14
   ps=q(1.06)*HL**2+FL**2+k-n*Y
  L=i<=2
  # HH,HD,y have denominators w^4 only when i=3,4,5. FD denominator w at i=1,2 only
  bdy=mul(y,0,0 if L else 1)
  fc=mul(FD,0,1 if L else 0)
  base=[mul(Y),bdy,mul(nu),mul(v),mul(v*v),mul(ps-FL**2),mul((FL-Fh)**2),mul(Y)-bdy-2*Fh*fc,-2*(FL-Fh)*fc,mul(FD**2,0,2 if L else 0)]
  for l in (0,1):
   A1=-mul(HL**2,l)
   A2=mul(HL**2,l)-2*mul(HL*HH,l,0 if L else 1)+mul(HH**2,l,0 if L else 2)
   L1=-2*mul(HH*HD,l,0 if L else 2)
   L2=-2*mul(HL*HD,l,0 if L else 1)-L1
   C=mul(HD**2,l,0 if L else 2)
   if l==0:
    for j0,val in enumerate([A1,A2,L1,L2,C]):base[5+j0]+=val
   else:base.extend([A1,A2,L1,L2,C])
  if i<=5:
   m2=w**4 if i>=3 else o
   div=m2-q(.15)*q(H)*(o if i>=3 else w)
   yield [d*div]+[f*div for f in base[:10]]+[f*m2 for f in base[10:]]
  else:yield [d]+base
def radial(H=1):
 for i,p in enumerate(stages):
  u,v=row(*p)
  n=8 if i<3 else (32 if i<=5 else 16)
  for L in polys(i,H):
   b=np.array([controls(f,u,v,n) for f in L],object)
   yield i,b[1:]/b[0]

def beta(b0,b1,pure=False):
 l,h=row(b0,b1)
 z=q(.15)+q(.78)*w
 rr=q(1.18)-q(.18)*w;r=rr*w*w
 dr=(q(2.36)-q(.54)*w)/q(.78)
 om=q(2.4)*z*(q(.93)-z)
 if b0==0:
  B=[r,om,rr,rr*(1-r),r*rr,dr,dr*r,dr**2*w**2]
 else:
  B=[r,om,r,r*(1-r),r*r,w*dr,w*dr*r,dr**2*w**2]
 return np.array([controls(f,l,h,6) for f in B],object)
def hinge(t):
 return q(2.4)*max(t-q(.32),0)**3+10*max(0,t-q(.60))**3 if t<=q(.73) else hinge(q(.73))*(t/q(.73))**2
def ang(a,b,m):
 l,h,p=row(a,b,m)
 t=w;u=1-w*w;g=R(0);gp=R(0)
 if a<.73:
  for x,c in [(q(.32),q(2.4)),(q(.6),10)]:
   if l>=x:
    g+=c*(t-x)**3;gp+=3*c*(t-x)**2
  mid=(l+h)/2
  ratio=g*(2*mid-t)/mid**2
 else:
  ratio=hinge(q(.73))*t/q(.73)**2;g=t*ratio;gp=2*ratio
 J= q(.4375)*o if m>.73 else q(1.244)+q(1.05)*(t if l<q(.32) else q(.32)*o)
 Q=p*hinge(p)
 acto=Q-g*t
 tao=[o,t,u,t*u,u*u*gp,u*g,2*t*t*u,t**2*u, t*g,u*ratio, t*u*ratio, t**2*u*ratio,ratio,J*acto,acto, t*g*u,t**2*g*u,t**3*g*u,u*acto,t*u*acto,t*t*u*acto,t]
 return np.array([controls(f,l,h,10) for f in tao],object)
def bound(m):
 return min(1,(.15*m+np.sqrt(1.3575*(1.38-m*m)))/1.38)
bins=[(.5,.152,-.027,0,.041,.0025,.06),(.60,.24,-.035,-.012,.035,0,.092),(1,1,-.035,-.020,.035,0,0)]
bs=[(0,.68,1),(.68,.77,.884),(.77,.85,.845),(.85,.90,.805),(.90,.93,.776),(.93,.96,.757),(.96,.969,.737),(.969,.985,.730),(.985,.994,.719),(.994,.998,.712),(.998,.999,.709),(.999,1,.708),(1,1,.708)]


def gates():
 for b0,b1,m in bs:
  z=q(.15)+q(.78)*q(b0);y=q(m)
  assert (z-q(.15)*y)**2>=q(1.3575)*(1-y*y)
 z=q(.15)+q(.78)*w
 for small in [0,1]:
  c=q(.65) if not small else q(.71875)
  k=q(.778) if not small else q(1.0625)
  t=1-q(.224)*w*w if not small else q(.6)*o
  A=(z-q(.15)*t)**2-q(1.3575)*(1-t*t)
  B=3*(1-c*w*(z+q(.3)*t)/3)**2+(1+2*t*t)*(2*c*w*z-1-c*c*w*w*q(1.425)/3-k*w*w)
  if not small:assert min(controls(A.exquo(w*w),q(0),q(.68),10))>q(.00023)
  f=B if small else B.exquo(w*w)
  print('guard',small,float(min(controls(f,q(0),q(.68),10))))
  assert min(controls(f,q(0),q(.68),10))>0
 for hi in (q(.152),q(.24)):
  T=(hi-w**3);D=1-2*w*w+w*hi
  assert min(controls(T*D.diff(w)-D*T.diff(w),q(.32),q(.60),5))>0
 g=q(2.4)*(w-q(.32))**3+10*(w-q(.60))**3
 for l,h in [(.6,.62),(.62,.63),(.63,.73)]:
  assert min(controls(w*g.diff(w)-q(6.3)*g,q(l),q(h),3))>0
 assert q(.352)*q(.73)**2>hinge(q(.73))
gates()
N=10**8
def fix(t):
 t=q(t);return int(t.numerator)*N//int(t.denominator)
def fx(L,k):
 assert np.max(abs(L))<=k
 return np.array([fix(t) for t in L.flat],dtype='int64').reshape(L.shape)
def mesh(data):
 for i in range(8):
  z=np.hstack([v for j,v in data if j==i])
  yield i,fx(z,1)[:,None,None,:]
def mul(a,b):
 assert np.max(np.abs(a))<=20*N and np.max(np.abs(b))<=20*N
 return (a*b)//N
def cost(a,b):
 assert np.max(np.abs(a))<=20*N and np.min(b)>0
 return 1+(a*a)//(4*b)
@lru_cache(None)
def support(b0,b1,l,t,idx):
 u=q(l);x=q(bins[idx][1])
 z0,z1=[q(.15)+q(.78)*q(i) for i in (b0,b1)]
 y=q(.15)
 if idx<2 and l>=.32:
  y=min(y,z1*(x-u**3)/(1-2*u*u+u*x))
 vp=fix(y-z0*u)+1
 vm=fix(q(.05)-z1*q(t))
 V=fix(q(1.38)-z0*z0-max(q(0),z0*u-q(.15))**2/(1-u*u))+1
 r=x-u**3
 R0=max(0,int(float(r)**(1/3)*N)+2)
 assert QQ(R0,N)**3>=r
 U=fix(r*QQ(R0,N)-r*r)+1
 return vp,vm,V,U
def test(dom,idx,i,rv,Bv,Av,DD,qp,qs):
 b0,b1,mt,l,t,m=dom
 cap,xx,d0,d1,k0,k1,_=bins[idx]
 d=fix(.15 if i<6 else .375)
 rho=int(i<=1)
 y,yy,nu,v,v2,p,pp,h,j,c,p0,p1,h0,j0,c0=rv
 r,om,r1,r2,r3,dr,dr2,dr3=Bv
 _,T,u,ut,u2gp,ug,ut22,ut2,tg,ur,utr,ut2r,ratio,joff,off,utg,ut2g,ut3g,uo,uto,ut2o,trr=Av
 vd=mul(v,fix(DD));y=y+vd
 P=p+vd*(1 if i<3 else -1)
 sc=mul(d,T)
 A=mul(P,r1)+mul(pp,r2)-mul(mul(fix(k1),r3),v2)+mul(mul(p0,r1)+mul(p1,r2),sc)
 L=mul(h+vd,dr)+mul(j,dr2)+mul(mul(h0,dr)+mul(j0,dr2),sc)
 C=fix(2.4)-mul(dr3,c+mul(c0,sc))
 H=mul(y,r)+mul(yy,N-r)-fix(k0)+om
 err=1000
 if b0==0:
  H-=mul(nu,fix(.352 if idx==2 else .065))*qp
  if idx==2:
   A+=mul(fix(.778),H); L+=mul(fix(1.30),H)
  else:
   A+=mul(fix(.85),H)-fix(.052); L+=mul(fix(1.15),H)
   assert H.min()>=fix(.2)+err
  return np.minimum(np.minimum(H,C)-err,A-err-cost(np.abs(L)+err,C-err))
 HA=H-mul(nu,tg+qp*off);F=3*HA+2*mul(nu,ratio)
 D=mul(u+ut22,H)+mul(nu,u2gp+2*ut2r-(utg+2*ut3g)-qp*(uo+2*ut2o))
 B=4*(mul(ut,H)+mul(nu,utr-ut2g-qp*uto))-rho*mul(nu,ug)
 A=A+2*(mul(u,H)+mul(nu,ur-utg-qp*uo))+mul(nu,qp*joff)
 E=mul(mul(fix(.24 if idx<2 else 0),v),r)
 B=B+mul(E,ut2)*(1-qs)+mul(mul(E,T),fix(l)-fix(xx))*qs
 vp,vm,V,U=support(b0,b1,l,t,idx)
 F-=err;D-=err;A-=err
 assert F.min()>fix(.010)
 A-=1+mul(np.abs(E)+err,np.abs(E)+err)*(U+1)//(4*F)+100
 if b0==1:
  return np.minimum(np.minimum(HA-err,D),A-cost(np.abs(B)+err,D))
 # pick a nonnegative integral dual suggestion and check it exactly at both endpoints
 cc=np.maximum(0,-(B*(vp/N)/D+L/C)/(2*((vp/N)**2/D+1/C+(V/N)/F)))
 if vp+vm<0:cc=np.minimum(cc,B*N/(-vp-vm))
 cc=np.maximum(0,np.rint(cc)).astype('int64')
 assert cc.max()<2*N and cc.min()>=0 and V>=0
 mm=np.maximum(np.abs(B+2*mul(cc,vp)),np.abs(B+2*mul(cc,vm)))+err+3
 val=A-cost(mm,D)-cost(np.abs(L+2*cc)+err,C-err)-1-mul(cc,cc)*(V+1)//F-100
 return np.minimum(np.minimum(C-err,HA-err),np.minimum(D,val))
def run():
 rd={cap:list(mesh(list(radial(cap)))) for cap in (.50,.60,.73,1)}
 for b0,b1,mt in bs:
  bv=fx(beta(b0,b1),6)[:,:,None,None]
  if b0==1:bv=bv[:,-1:]
  worst=[]
  for idx,(cap,xx,d0,d1,k0,k1,U) in enumerate(bins):
   m=min(cap,mt)
   tt=sorted(set([0,m]+([t for t in [.16,.32,.45,.50,.6,.67,.73,.80]+([.08,.24,.35,.38,.42,.475,.525,.55,.575] if b0>=.994 else [])+([.75,.77,.79,.82,.84,.86] if b0<.969 else []) if t<m] if b0>0 else [])))
   for lo,hi in zip(tt,tt[1:]):
    av=fx(ang(lo,hi,m),1)[:,None,:,None]
    if b0==0:av=av[:,:,-1:]
    for i,rv in rd[cap if idx<2 else (.73 if b0>=.969 else 1)]:
     for DD,qp,qs in product([d0,d1],[0,1],([0,1] if idx<2 and b0>0 else [0])):
      v=test((b0,b1,mt,lo,hi,m),idx,i,rv,bv,av,DD,qp,qs)
      mn=float(v.min())/N
      worst.append((mn,(lo,hi),idx,i,DD,qp))
  print(b0,len(worst),min(worst),flush=True);assert min(worst)[0]>0
run()

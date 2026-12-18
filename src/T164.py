# T164 exact audit. Requires sympy and numpy.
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
stages=[(0,.7),(.7,.95),(.95,1),(.998512,1),(.983584,.998513),(.948320,.983585),(.928491,.948321),(.907142,.928492),(.851339,.907143),(0,.851340)]
def polys(i,H,cut):
 a,h,j,j2,j3,k,n,c,e=row(.89,.735,.22,.57,.65,.0065,.82,.32,.11)
 if i<=2:
  HL=-q(.155)-q(.47)*w;HH=-c*(1-2*e*w)
  FL=j-(q(.075)/q(.7) if i==0 else 0);Fh=h
  FD=o*(FL-h) if i==0 else (j-h)*w-q(.075)*o 
  HD=c*(1-e*w)-q(.155)-q(.235)*w
  Y=q(.128)-q(.024)*w+q(.1039)*w*w
  y=h*h+c*c*(1-e*w)
  ps=q(.128)-q(.048)*w+q(.3117)*w*w
  nu=q(.90)*w
  v=o
  d=o if i==0 and cut and not cut[1] else w*w
  def mul(x,i1=0,i2=0):
   return (R(x)*d*w**i1).exquo((w**i2) if i!=0 else o)
 else:
  FL=j if i==3 else (j2 if i==4 else j3)
  HL=-q(.70)*a*w**17;Fh=h
  FD=FL-h-(q(.075)+(min(FL,j2)-j)*q(1.015)+max(0,FL-j2)*q(1.18))*w**10
  if i<=7:
   HH=-c*(w**10-2*e)
   HD=a*w**27-q(1.28)*w**20+c*(w**10-e)
   y=h*h*w**10+c*c*(w**10-e)
   d=w**30
  else:
   HH=0*o
   HD=a*w**17-(q(1.28)-c*q(2.65)*(1-e*q(2.65)))*w**10
   y=h*h+c*c*q(2.65)*(1-e*q(2.65))*w**10
   d=o
  nu=q(.95)*o; v=w**20
  def mul(x,i1=0,i2=0):
   return (R(x)*d).exquo(w**(10*(i1+(i2 if i<=7 else 0))))
 for top in ([True] if i<=2 else [False,True]):
  if i>2:
   W=w**18*(1-q(.20)*(1-w)-(0 if top else q(.8))*(1-w)**2)
   cp=q(1.06)*(q(.7)*a)**2/(q(2.4)-n)
   b0=(FL**2+k)/(1+n)
   delay1=(min(FL,j2)**2-j**2)*((q(1.0274677) if top else q(1.0274678))-1)/(1+n)
   delay2=max(0,FL**2-j2**2)*((q(1.3515286) if top else q(1.3515287))-1)/(1+n)
   assert 1-a*a+cp-b0-delay1-delay2>0
   Y=b0+(1-a*a+cp-b0-delay1-delay2)*W-cp*w**34
   ps=q(1.06)*HL**2+FL**2+k-n*Y
  L=i<=2
  # HH,HD,y have denominators w^4 only when i=3,4,5. FD denominator w at i=1,2 only
  add=q(.00185) if cut else q(0)
  bdy=mul(y,0,0 if L else 1)
  fc=mul(FD,0,1 if L else 0)
  base=[mul(o if L else w**10),mul(Y),bdy,mul(nu),mul(v),mul(v*v),mul(ps-FL**2),mul((FL-Fh)**2),mul(Y)-bdy-2*Fh*fc,-2*(FL-Fh)*fc,mul(FD**2,0,2 if L else 0)]
  for l in (0,1):
   A1=-mul(HL**2,l)
   A2=mul(HL**2,l)-2*mul(HL*HH,l,0 if L else 1)+mul(HH**2,l,0 if L else 2)
   L1=-2*mul(HH*HD,l,0 if L else 2)
   L2=-2*mul(HL*HD,l,0 if L else 1)-L1
   C=mul(HD**2,l,0 if L else 2)
   if l==0:
    for j0,val in enumerate([A1,A2,L1,L2,C]):base[6+j0]+=val
   else:base.extend([A1,A2,L1,L2,C])
  if cut:
   slope,cst=cut
   correction=slope*mul(o)
   if cst: correction+=cst*(d.exquo(w))
   base[1]+=correction; base[8]+=correction; base[6]+=slope*mul(o)
  if i in (3,4) and cut is None:base[3]=q(.9)*d.exquo(w**10)
  if i<=6:
   m2=w**10 if i>=3 else o
   div=m2-q(.22)*q(H)*(o if i>=3 else w)
   yield [d*div]+[f*div for f in base[:11]]+[f*m2 for f in base[11:]]
  else:
   yield [d]+base
@lru_cache(None)
def radial(H=1):
 out=[]
 pcs=[]
 xp=row(0,.33,.70,.76,.84,.90)
 yp=row(0,.001,-.0023,-.00090,-.00006,0)
 for l,h,r,t in zip(xp,xp[1:],yp,yp[1:]):
  d=(t-r)/(h-l);c=r-l*d
  pcs.append((0 if h<=q(.70) else 1,(F(int(l.numerator),int(l.denominator)),F(int(h.numerator),int(h.denominator))),(d,c)))
 mid=.994607
 assert q(mid)**10*19<18<q(.994608)**10*19
 for i,p,cut in pcs+[(1,(.90,.95),False),(2,(.95,1),False),(3,stages[3],None),(4,(mid,stages[4][1]),None),(4,(stages[4][0],.994608),False)]+[(i,p,False) for i,p in enumerate(stages) if i>4]:
  u,v=row(*p)
  n=8 if i<3 else (80 if i<=7 else 40)
  for L in polys(i,H,cut):
   b=np.array([controls(f,u,v,n) for f in L],object)
   raw=b[1:]/b[0]
   assert np.max(abs(raw))<=1 and np.max(abs(raw[6:11]))<=q(.90) and np.max(abs(raw[1:3]))<=q(.95)
   out.append((3 if i==4 and cut is None else i,raw))
 return out
@lru_cache(None)
def beta(b0,b1,sm=False):
 l,h=row(b0,b1)
 z=q(.22)+q(.74)*w
 G=q(.18)+q(.40)*w+q(.30)*w**4
 rr=1+G*(1-w);r=rr*w*w; dr=r.diff(w)
 om=q(2.4)*z*(q(.96)-z)
 et=q(.2)*r*(1-r)*(1-q(.4)*r**5)
 if sm:
  B=[r,om,rr,rr*(1-r),r*rr,dr.exquo(w)/q(.74),dr.exquo(w)*r/q(.74),dr**2/q(.74)**2,et,et.diff(w).exquo(w)/q(.74),et.exquo(w*w)]
 else:
  B=[r,om,r,r*(1-r),r*r,dr/q(.74),dr*r/q(.74),dr**2/q(.74)**2,et,et.diff(w)/q(.74),et]
 return np.array([controls(f,l,h,50) for f in B],object)
def hinge(t):
 return q(.33)*q(.73)**2*(max(0,t-q(.24))/q(.49))**3 if t<=q(.73) else min(q(.36),q(.33)+q(.30)*(t-q(.73)))*t**2
@lru_cache(None)
def ang(a,b,m):
 l,h,p=row(a,b,m)
 t=w;u=1-w*w;g=R(0);gp=R(0)
 if a<.73:
  if a>=.24:g=q(.33)*q(.73)**2*((t-q(.24))/q(.49))**3
  gp=g.diff(w)
  mid=(l+h)/2
  ratio=g*(2*mid-t)/mid**2
 else:
  ratio=((q(.33)+q(.30)*(t-q(.73))) if a<.83 else q(.36))*t;g=t*ratio;gp=g.diff(w)
 # J=2γ−(4γ+1)^2/(4(k+2γ)), γ=1+t/m, k=2 globally if m>.73
 k=3*p/(p-q(.24)) if m<=.73 else q(2)
 if l>=q(.70):k=3*q(.72)/q(.48) if p>q(.73) else k
 def fun(v):
  C=1
  return 2*C-(4*C+1)**2/(4*(k+2*C))
 J=fun(l)+(t-l)*(fun(h)-fun(l))/(h-l)
 Q=p*hinge(p)
 acto=Q-g*t
 G0=q(.22 if a>=.69 else .20)*g*u*u/(h*h)
 tao=[G0,t,u,t*u,u*u*gp,u*g,2*t*t*u,t**2*u,t*g,u*ratio,t*u*ratio,t**2*u*ratio,ratio,J*acto,acto,t*g*u,t**2*g*u,t**3*g*u,u*acto,t*u*acto,t*t*u*acto,t*G0,t*t*G0]
 return np.array([controls(f,l,h,10) for f in tao],object)
def quick(a):
 z=.22+.74*a; m=1.330; h=.177
 t=(h*z+np.sqrt((m-h*h)*(m-z*z)))/m
 if a<.65:
  h=.22
  t=(h*z+np.sqrt((m-h*h)*(m-z*z)))/m
 return min(1.,np.ceil((t+.00001)*1000)/1000.)
N=10**8
def fix(t):
 t=q(t);return int(t.numerator)*N//int(t.denominator)
def fx(L,k):
 assert np.max(abs(L))<=k
 return np.array([fix(t) for t in L.flat],dtype='int64').reshape(L.shape)
def mul(a,b):
 assert np.max(np.abs(a))<=20*N and np.max(np.abs(b))<=20*N
 return (a*b)//N
def cost(a,b):
 assert np.max(np.abs(a))<=20*N and np.min(b)>0
 return 1+(a*a)//(4*b)
def gate():
 for a,l,h in [(1.015,1.0274677,1.0274678),(1.18,1.3515286,1.3515287)]:
  assert q(l)**50<q(a)**91<q(h)**50
 for i,a in enumerate([1.015,1.18,1.7,2.1,2.65,5]):
  assert q(stages[i+3][0])**10*q(a)<1<q(stages[i+4][1])**10*q(a)
gate()
@lru_cache(None)
def rad(p):
 out=[]
 for lo,hi in [(0,2),(3,3),(4,4),(5,6),(7,9)]:
  x=np.hstack([v for i,v in radial(p) if lo<=i<=hi])
  out.append((lo,fx(x,1)[:,None,None,:]))
 return out
@lru_cache(None)
def support(b0,b1,t0,t1,wide=False):
 a=q(.20);l,h=row(t0,t1)
 z=q(.22)+q(.74)*q(b0);z1=q(.22)+q(.74)*q(b1)
 out=[]
 for al,ah,m in ([(.10,.22,1.33)] if wide else [(.10,.177,1.330),(.177,.182,1.328),(.182,.187,1.309),(.187,.192,1.289),(.192,.198,1.270),(.198,.205,1.217),(.205,.209,1.16),(.209,.215,1.104),(.215,.22,1.033)]):
  al,ah,m=row(al,ah,m)
  yp=ah-z*l;ym=al-z1*h
  cap=m-z*z-max(0,-yp)**2/(1-l*l)
  if cap>=0:out.append((fix(ym),fix(yp)+1,fix(cap)+2))
 return out
def vals(i,rv,Bv,Av,b0,b1,l,h,price):
 d=fix(.22 if i<7 else QQ(110,269))
 rho=int(i<=3)
 v1,y0,yy,nu,v,v2,p,pp,hh,j,c,p0,p1,h0,j0,c0=rv
 r,om,r1,r2,r3,dr,dr2,dr3,eta,etad,ea=Bv
 G0,T,u,ut,u2gp,ug,ut22,ut2,tg,ur,utr,ut2r,ratio,joff,off,utg,ut2g,ut3g,uo,uto,ut2o,G1,G2=Av
 sc=mul(d,T)
 err=price
 C=fix(2.4)-mul(dr3,c+mul(c0,sc))-err
 V=mul(p,r1)+mul(pp,r2)+mul(mul(p0,r1)+mul(p1,r2),sc)-(ea if i<3 else 0)
 L0=mul(hh,dr)+mul(j,dr2)+mul(mul(h0,dr)+mul(j0,dr2),sc)-mul(v1,etad)
 H0=mul(y0,r)+mul(yy,N-r)-fix(.035)+om-mul(v1,eta)
 for DD in [-.0605,-.04994,-.047]:
  if DD==-.047:
   d=fix(.21 if i<7 else QQ(105,269));sc=mul(d,T)
   C=fix(2.4)-mul(dr3,c+mul(c0,sc))-err
   V=mul(p,r1)+mul(pp,r2)+mul(mul(p0,r1)+mul(p1,r2),sc)-(ea if i<3 else 0)
   L0=mul(hh,dr)+mul(j,dr2)+mul(mul(h0,dr)+mul(j0,dr2),sc)-mul(v1,etad)
  vd=mul(v,fix(DD))
  A=V+(1 if i<3 else -1)*mul(r1,vd)
  L=L0+mul(dr,vd)
  H=H0+mul(r,vd)
  assert C.min()>N//100
  if not b0:
   for bend in [H,H-mul(nu,fix(.36))]:
    AA=A+mul(fix(.65),bend)-err
    LL=L+mul(fix(.96),bend)
    yield min(C.min(),bend.min()-err,(AA-cost(abs(LL)+err,C)).min())
   continue
  for qp in [0,1]:
   HA=H-mul(nu,tg+qp*off); FF=3*HA+2*mul(nu,ratio)-err
   D=mul(u+ut22,H)+mul(nu,u2gp+2*ut2r-(utg+2*ut3g)-qp*(uo+2*ut2o)+G2)-err
   B=4*(mul(ut,H)+mul(nu,utr-ut2g-qp*uto))-rho*mul(nu,ug)+2*mul(nu,G1)
   AA=A+2*(mul(u,H)+mul(nu,ur-utg-qp*uo))+mul(nu,qp*joff+G0)-err
   assert min(FF.min(),D.min())>N//200
   yield min(HA.min()-err,D.min(),C.min())
   for iw,(vm,vp,cap) in enumerate(support(b0,b1,l,h,True)+support(b0,b1,l,h)):
    cc=np.maximum(0,-(B*(vp/N)/D+L/C)/(2*((vp/N)**2/D+1/C+(cap/N)/FF)))
    if vp+vm<0:cc=np.minimum(cc,B*N/(-vp-vm))
    cc=np.maximum(0,np.rint(cc)).astype('int64')
    assert cc.min()>=0 and cc.max()<2*N 
    mm=np.maximum(abs(B+2*mul(cc,vp)),abs(B+2*mul(cc,vm)))+err+3
    val=AA-cost(mm,D)-cost(abs(L+2*cc)+err,C)-1-mul(cc,cc)*cap//FF-300
    if iw==0:
     if val.min()>0:
      yield val.min();break
    else:yield val.min()
@lru_cache(None)
def beta_lift(b0,b1,step):
 x=fx(beta(b0,b1,b0==0),7)
 pts=list(range(0,50,step))+[50]
 u=np.zeros(x.shape[0],dtype='int64')
 for k,h in zip(pts,pts[1:]):
  err=np.abs(x[:,k:h+1]*(h-k)-x[:,k:k+1]*np.arange(h-k,-1,-1)-x[:,h:h+1]*np.arange(h-k+1))
  u=np.maximum(u,err.max(axis=1)//(h-k)+3)
 r,om,r1,r2,r3,dr,dr2,dr3,et,ed,ea=u
 dH=(206*r+99)//100+om+et
 dV=(141*r1+135*r2+99)//100+ea
 dL=(141*dr+135*dr2+99)//100+ed
 dC=(135*dr3+99)//100
 err=1500+max(dV+2*dH,dL+dH,dC,4*dH)
 return x[:,pts,None,None],err
def choose(b0,b1):
 for step in (25,10,5,3,2,1):
  bv,price=beta_lift(b0,b1,step)
  if price<(200000 if b1<=.65 else 35000):return bv,price
 raise RuntimeError()
@lru_cache(None)
def pm(b0):
 if not b0:return 1.
 m=float(quick(b0))
 z=q(.22)+q(.74)*q(b0);p=q(m);a=q(.22 if b0<.65 else .177)
 g=(z-a*p)/(q(1.33)-a*a)
 assert 0<g<q(.70) and (p-g*a)**2-1+2*g*z-q(1.33)*g*g>=0
 assert b0<.65 or (q(3.86)+2*a)*g>2*p
 return m
def box(b0,b1,l,h,i,depth=0):
 m=pm(b0);h=min(h,m)
 if h<=l:return (N,depth)
 if b0>=.98:
  Z=q(.22)+q(.74)*q(b0);pmx=q(m);a=q(.177);l0=q(l);h0=q(h)
  c=(Z-a*pmx)/(q(1.33)-a*a)
  res=pmx*(1-2*c*Z+c*c*q(1.33))+2*c*a-c*c*a*Z-(pmx-h0)*max(0,l0-c*q(.22))**2
  assert 2-c*Z-q(3.86)*pmx*c<0
  if res<q(.38):return (N,depth)
 bv,price=choose(b0,b1);av=fx(ang(l,h,m),1)[:,None,:,None]
 if not b0:av=av[:,:,-1:]
 rm=next(v for v in [.70,.73,.75,.76,.77,.78,.79,.80,.81,.82,.84,.86,.88,.94,1.] if h<=v)
 lo,rv=rad(rm)[i]
 v=min(vals(lo,rv,bv,av,b0,b1,l,h,price))
 if v>0:return (v,depth)
 if depth>8 or not b0:
  print('FAIL',b0,b1,l,h,m,i,float(v/N),flush=True)
  raise AssertionError()
 if b1-b0>1.15*(h-l):
  c=round((b0+b1)/2,10)
  u=box(b0,c,l,h,i,depth+1);v=box(c,b1,l,h,i,depth+1)
 else:
  c=round((l+h)/2,10)
  u=box(b0,b1,l,c,i,depth+1);v=box(b0,b1,c,h,i,depth+1)
 return (min(u[0],v[0]),max(u[1],v[1]))
ts=[0,.50,.54,.58,.62,.65,.69,.72,.74,.76,.78,.80,.82,.84,.86,.88,.90,.915,.93,.95,.97,.983,.987,.989,.990]
def aperture():
 Z=q(.9526);p=q(.6834);c=q(.6406);a=q(.1764)
 assert q(2.0115)-q(.85)*a/q(.22)<q(1.33)
 assert (p-c*a)**2>1-2*c*Z+q(1.33)*c*c
 assert (q(3.86)+2*a)*c>2*p and 2-c*Z-q(3.86)*p*c<0
 assert p*(1-2*c*Z+q(1.33)*c*c)+2*c*a-c*c*a*Z<q(.38)
 t=1-q(.21)*w*w; z=q(.22)+q(.74)*w
 F=(z-q(.22)*t)**2-q(1.2816)*(1-t*t)
 K=3*(1-q(.48)*w*(z+q(.44)*t)/3)**2+(1+2*t*t)*(q(.96)*w*z-1-q(.48)**2*q(1.4268)*w*w/3-q(.65)*w*w)
 for e in (F,K):assert min(controls(e.exquo(w*w),q(0),q(.5),10))>0
aperture()
def run():
 for b0,b1 in zip(ts,ts[1:]):
  tt=[0,.24,.40,.55,.65,.70,.73,.75,.77,.79,.81,.83,.86,.89,.93,1] if b0 else [0,1]
  rows=[box(b0,b1,l,h,i) for l,h in zip(tt,tt[1:]) if l<pm(b0) for i in range(5)]
  print('beta',b0,b1,'min',float(min(r[0] for r in rows)/N),'depth',max(r[1] for r in rows),flush=True)
run()
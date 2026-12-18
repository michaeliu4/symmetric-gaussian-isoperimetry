# T165 exact audit. Requires sympy and numpy.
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
 xp=row(0,.33,.70,.72,.76,.84,.89,.90)
 yp=row(0,.001,-.0023,F(-11,6000),-.00090,-.00006,-.00001,0)
 for l,h,r,t in zip(xp,xp[1:],yp,yp[1:]):
  d=(t-r)/(h-l);c=r-l*d
  pcs.append((0 if h<=q(.70) else 1,(F(int(l.numerator),int(l.denominator)),F(int(h.numerator),int(h.denominator))),(d,c)))
 mid=.994607
 assert q(mid)**10*19<18<q(.994608)**10*19
 for i,p,cut in pcs+[(1,(.90,.94),False),(1,(.94,.95),False),(2,(.95,1),False),(3,stages[3],None),(4,(mid,stages[4][1]),None),(4,(stages[4][0],.994608),False)]+[(i,p,False) for i,p in enumerate(stages) if i>4]:
  u,v=row(*p)
  n=8 if i<3 else (80 if i<=7 else 40)
  for L in polys(i,H,cut):
   b=np.array([controls(f,u,v,n) for f in L],object)
   raw=b[1:]/b[0]
   assert np.max(abs(raw))<=1 and np.max(abs(raw[6:11]))<=q(.9) and np.max(abs(raw[1:3]))<=q(.95)
   G=R(L[0]) # ratio of shoulder P correction
   if i>1:aux=0*raw[0]
   elif v<=q(.72):aux=raw[0]
   elif v<=q(.90):aux=np.array(controls(4*(q(.90)-w)*G.exquo(w),u,v,n),object)/b[0]
   else:aux=0*raw[0]
   assert np.max(abs(aux))<=1
   out.append((3 if i==4 and cut is None else i,np.vstack((raw,aux)),v))
 return out
def hinge(t):
 return q(.33)*q(.73)**2*(max(0,t-q(.24))/q(.49))**3 if t<=q(.73) else min(q(.36),q(.33)+q(.30)*(t-q(.73)))*t**2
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
def beta_lift(b0,b1,step):
 x=fx(beta(b0,b1,b0==0),7)
 pts=list(range(0,50,step))+[50]
 u=np.zeros(x.shape[0],dtype='int64')
 for k,h in zip(pts,pts[1:]):
  err=np.abs(x[:,k:h+1]*(h-k)-x[:,k:k+1]*np.arange(h-k,-1,-1)-x[:,h:h+1]*np.arange(h-k+1))
  u=np.maximum(u,err.max(axis=1)//(h-k)+3)
 r,om,r1,r2,r3,dr,dr2,dr3,et,ed,ea,X,Xd=u
 dH=(210*r+99)//100+om+et
 dV=(145*r1+140*r2+99)//100+ea
 dL=(145*dr+140*dr2+99)//100+ed
 dC=(140*dr3+99)//100
 err=2600+max(dV+2*dH+6*X,dL+dH+X+2*Xd,dC,4*dH+4*X)
 return x[:,pts,None,None],err
def beta(b0,b1,sm=False):
 l,h=row(b0,b1)
 z=q(.22)+q(.71)*w
 G=q(.18)+q(.40)*w+q(.30)*w**4
 r=(1+G*(1-w))*w*w; dr=r.diff(w)
 om=q(1.75)*z*(q(.93)-z)
 et=q(.2)*r*(1-r)*(1-q(.4)*r**5)
 X=q(.22)*(1-w)*((w-q(.84))/q(.16))**4 if b0>=.84 else 0*o
 B=[r,om,r,r*(1-r),r*r,dr/q(.71),dr*r/q(.71),dr**2/q(.71)**2,et,et.diff(w)/q(.71),et,X,X.diff(w)/q(.71)]
 return np.array([controls(f,l,h,50) for f in B],object)

@lru_cache(None)
def geometry(x0,x1,t0,t1):
 e,x,l,h=row(x0,x1,t0,t1)
 u=x-l**3; un=max(0,e-h**3)
 if u<0 or (l**3>0 and u*u<q(.10)**2*(1-h*h)**3):return None
 w0=1-h*h
 def too(p):
  if p**3>u:return True
  return (u-p**3)**2<q(.10)**2*max(0,w0-p*p)**3
 hi=q(.73);lo=q(.24)
 assert too(hi)
 for _ in range(12):
  p=(lo+hi)/2
  if too(p): hi=p
  else:lo=p
 m=min(hi,q(.691)) if x>q(.3) else hi
 shift=max(0,min(q(.1),(m*w0-u)/(q(10)*m-w0)))
 J=u-2*shift*w0+q(10)*shift**2
 qo=min(u*hinge(m)/m**2,J*hinge(m)/(m-shift)**2)
 if x>q(.30):qo=min(qo,q(.691)*hinge(q(.691))-l*hinge(l))
 var=m*u-2*shift*(m*w0-u)+shift**2*(m*q(10)-w0)-un**2/(1-l*l)
 if var<0:return None
 return m,qo,fix(var)+2

@lru_cache(None)
def vec(x0,x1,a,b):
 e,x,l,h=row(x0,x1,a,b)
 m,qo,var=geometry(x0,x1,a,b)
 t=w;u=1-w*w;g=R(0)
 if a>=.24:g=q(.33)*q(.73)**2*((t-q(.24))/q(.49))**3
 gp=g.diff(w)
 mid=(l+h)/2
 ratio=g*(2*mid-t)/mid**2
 k=3*m/(m-q(.24))
 def fun(v):
  if m>q(.60) and a>=.38:return 2-25/(4*(k+2))
  C=1+v/m if v>=q(.24) else m/(m-v)
  return 2*C-(4*C+1)**2/(4*(k+2*C))
 J=fun(l)
 if a>=.24:J+=(t-l)*(fun(h)-fun(l))/(h-l)
 G0=(q(.20)/(1-q(.10)*l)+(q(.0202)/h if h<=q(.56) and x<=q(.224) else 0))*u*u*g*(3*mid-2*t)/mid**3 if a>=.24 and (m<=q(.60) or a>=.38) else 0*o
 tao=[o,t,u,t*u,u*u*gp,u*g,2*t*t*u,t**2*u,t*g,u*ratio,t*u*ratio,t**2*u*ratio,ratio,J*qo,o*qo,t*g*u,t**2*g*u,t**3*g*u,u*qo,t*u*qo,t*t*u*qo,t*(t-e),t*(t-x),G0,2*t*G0,t*t*G0]
 return fx(np.array([controls(f,l,h,10) for f in tao],object),1)[:,None,:,None]

def pair(b0,b1,x0,x1,l,h):
 if b0==1:return (0,0,0)
 l,h,x=row(l,h,x1)
 z=q(.22)+q(.71)*q(b0);zu=q(.22)+q(.71)*q(b1)
 if x*zu<q(.10):return None
 vm=q(.10)-zu*h;vp=q(.22)-z*l
 if x<l: vp=min(vp,-z*(l-x)*(1-l*l)/(1-2*l*l+l*x))
 cap=q(1.330)-z*z-max(0,-vp)**2/(1-l*l)
 if cap<0 or vm>vp:return None
 return fix(vm),fix(vp)+1,fix(cap)+2

def vals(arm,rv,Bv,Av,b0,b1,l,h,price,x0,x1,pair0):
 i,scost,dt=arm
 pure=b0==1;active=x1<=.2244

 rho=int(i<=3)
 v1,y0,yy,nu,v,v2,p,pp,hh,j,c,p0,p1,h0,j0,c0,aux=rv
 r,om,r1,r2,r3,dr,dr2,dr3,eta,etad,ea,xb,xd=Bv
 _,T,u,ut,u2gp,ug,ut22,ut2,tg,ur,utr,ut2r,ratio,joff,off,utg,ut2g,ut3g,uo,uto,ut2o,vp0,vm0,G0,G1,G2=Av
 vm,vp,cap=pair0
 X0,X1=row(x0,x1)
 var=geometry(x0,x1,l,h)[2]
 def D0(t):return -q(.1)*min(t,q(.224))-q(.08)*min(q(.031),max(0,t-q(.224)))-q(.035)*min(q(.045),max(0,t-q(.255)))
 maxB=q(.22)
 ll=q(l)
 if ll>X1:
  rv0=(X1-ll**3)/(1-2*ll**2+ll*X1)
  zl=q(.22)+q(.71)*q(b0)
  if pure:zl=q(.93)+q(.03)*max(0,min(1,(X0-q(.224))/q(.156)))
  maxB=min(maxB,2*rv0/zl/(1+(ll-rv0)**2/(1-ll**2)))
 for c1 in [.20,.205,.21,.215,.22]:
  if (X1-q(l)**3)**2*4<=q(c1)**2*(1-q(l)**2)**3 or c1==.22:
   maxB=min(maxB,q(c1));break
 if maxB<q(.20):
  yield N;return
 
 edges=[(maxB,D0(X1)-q(.0338)),(maxB,D0(X0)-q(.020))]
 for bm,DD in edges:
  d=fix(bm if i<7 else bm/q(.538))
  sc=mul(d,T)
  err=price
  C=fix(min(q(2.4),q(1.75)+q(4.26)*(1-q(b1))))-mul(dr3,c+mul(c0,sc))-err
  V=mul(p,r1)+mul(pp,r2)+mul(mul(p0,r1)+mul(p1,r2),sc)-(ea if i<3 else 0)
  A0,HN,Lmin,Lmax,Cm=(0,0,0,0,0) if not active or scost==0 else (.0008,.0007,.001,.0017,.00045) if scost==1 else (.0032,.002,.0092,.0031,.0062) if scost==2 else (.0015,.0012,.0028,.00235,.00174) if scost==4 else (.002,.00161,.0045,.0031,.0032) if scost==5 else (.0033,.002,.0104,.002,.0062)
  V=V-mul(fix(A0),r)-dt*xb;C=C-mul(fix(Cm),dr3)
  L0=mul(hh,dr)+mul(j,dr2)+mul(mul(h0,dr)+mul(j0,dr2),sc)-mul(v1,etad)
  E=mul(fix(.30 if x1<=.224 else .24 if x1<=.255 else .105 if x1<=.30 else 0),mul(v,r))
  H0=mul(y0,r)+mul(yy,N-r)-fix(.035)-fix(.801*max(0,min(.00539,.223607-x0)) if active else 0)+om-mul(v1,eta)
 
  vd=mul(v,fix(DD))
  A=V+(1 if i<3 else -1)*mul(r1,vd)
  L=L0+mul(dr,vd)
  L=L-mul(aux,xd)
  ldc=mul(fix(Lmin),dr);ldcp=mul(fix(Lmax),dr)
  H=H0+mul(r,vd)-mul(fix(HN),r)-mul(aux,xb)
  assert C.min()>N//100
  for qp in [0,1]:
   HA=H-mul(nu,tg+qp*off); FF=3*HA+2*mul(nu,ratio)-err
   D=mul(u+ut22,H)+mul(nu,u2gp+2*ut2r-(utg+2*ut3g)-qp*(uo+2*ut2o)+G2)-err
   B=4*(mul(ut,H)+mul(nu,utr-ut2g-qp*uto))-rho*mul(nu,ug)+mul(nu,G1)
   AA=A+2*(mul(u,H)+mul(nu,ur-utg-qp*uo))+mul(nu,qp*joff+G0)-err
   if FF.min()<500000 or D.min()<100:yield -N;continue
   yield min(HA.min()-err,D.min(),C.min())
   B1=B+mul(vp0,E);B0=B+mul(vm0,E)
   cc=0 if pure else np.maximum(0,-(B1*(vp/N)/D+L/C)/(2*((vp/N)**2/D+1/C+(cap/N)/FF)))
   if not pure:
    if vp+vm<0:cc=np.minimum(cc,((B1+B0)*.5)*N/(-vp-vm))
    cc=np.maximum(0,np.rint(cc)).astype('int64')
    assert cc.min()>=0 and cc.max()<2*N
   mm=np.maximum(abs(B1+2*mul(cc,vp)),abs(B0+2*mul(cc,vm)))+err+3
   val=AA-cost(mm,D)-(0 if pure else cost(np.maximum(L+2*cc+ldcp,-L-2*cc+ldc)+err,C))-1-(mul(cc,cc)*cap+(mul(abs(E)+err,abs(E)+err)*var)//4)//FF-350
   yield val.min()

@lru_cache(None)
def rad(p):
 out={}
 for i,L,v in radial(p):
  k=(i,0 if i==0 or i>5 or (i==1 and v<=q(.76)) else 1 if i==1 and v<=q(.89) else 4 if i==1 and v<=q(.94) else 5 if i==1 else 2 if i==2 else 3,1 if i<=1 and v<=q(.72) else -4 if i<=1 and v<=q(.90) else 0)
  out.setdefault(k,[]).append(L)
 return [(k,fx(np.hstack(t),1)[:,None,None,:]) for k,t in out.items()]
@lru_cache(None)
def points(b0,b1):
 if b0==1:
  bv=np.zeros((13,1,1,1),np.int64); bv[0]=bv[2]=bv[4]=N
  return bv,3000
 for step in [25,15,10,5,3,1]:
  bv,price=beta_lift(b0,b1,step)
  price=2*price+3000
  if price<(20000 if b0>=.997 else 50000 if b0>=.97 else 100000 if b0>=.9 else 400000 if b0>.72 else 1200000):return bv,price
 raise AssertionError()

def check(box,depth=0):
 b0,b1,x0,x1,l,h=box
 bv,price=points(b0,b1)
 if geometry(x0,x1,l,h) is None:return []
 pair0=pair(b0,b1,x0,x1,l,h)
 if pair0 is None:return []
 av=vec(x0,x1,l,h)
 y=min((min(vals(i,rv,bv,av,b0,b1,l,h,price,x0,x1,pair0)),i) for i,rv in rad(next(j for j in [.36,.42,.48,.52,.55,.56,.6,.65,.68,.691] if h<=j)))
 if y[0]>0:return [(y[0],box,y[1],depth)]
 if depth>=12:
  raise ArithmeticError(y,box)
 k=max([2,4,0],key=lambda i:(box[i+1]-box[i])*(1,.01,3,0,1.2)[i])
 v=(box[k+1]+box[k])/2
 return check(box[:k+1]+(v,)+box[k+2:],depth+1)+check(box[:k]+(v,)+box[k+1:],depth+1)
def go(pair):
 b0,b1=pair
 xx=[.10,.16,.19,.21,.214,.216,.218,.22,.222,.224]
 tt=[0,.24,.3,.34,.38,.42,.46,.48,.50,.52,.54,.55,.56]+([.58,.6,.62,.64,.65,.66,.67,.68,.69,.691] if b0==1 else [])
 out=[]
 for x0,x1 in zip(xx,xx[1:]):
  for l,h in zip(tt,tt[1:]):
   if x1<=.224 and l>=.56:break
   out+=check((b0,b1,x0,x1,l,h))
 return pair,len(out),max(a[3] for a in out),min(out)
if __name__=='__main__':
 import multiprocessing as mp
 bb=[.31,.64,.78,.84,.89,.94,.97,.99,.997,1]
 with mp.get_context('fork').Pool(3) as P:
  for r in P.imap_unordered(go,[(1,1)]+list(zip(bb[::-1][1:],bb[::-1]))):print(r,flush=True)

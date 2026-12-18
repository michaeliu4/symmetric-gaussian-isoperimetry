# T160 exact derivative. Run beside T159.py.
from pathlib import Path
exec(Path(__file__.replace('160.py','159.py')).read_text().split('def run():')[0])

def beta(b0,b1,sm=False):
 l,h=row(b0,b1)
 z=q(.20)+q(.73)*w
 G=q(.18)+q(.40)*w+q(.30)*w**4
 rr=1+G*(1-w);r=rr*w*w; dr=r.diff(w)
 om=q(1.75)*z*(q(.93)-z)
 et=q(.2)*r*(1-r)*(1-q(.4)*r**5)
 B=[r,om,r,r*(1-r),r*r,dr/q(.73),dr*r/q(.73),dr**2/q(.73)**2,et,et.diff(w)/q(.73),et]
 return np.array([controls(f,l,h,50) for f in B],object)

@lru_cache(None)
def geometry(x0,x1,t0,t1):
 e,x,l,h=row(x0,x1,t0,t1)
 u=x-l**3; un=max(0,e-h**3)
 if u<0 or (l**3>0 and u*u<q(.075)**2*(1-h*h)**3):return None
 w0=1-h*h
 def too(p):
  if p**3>u:return True
  return (u-p**3)**2<q(.075)**2*max(0,w0-p*p)**3
 hi=q(.73);lo=q(.24)
 assert too(hi)
 for _ in range(12):
  p=(lo+hi)/2
  if too(p): hi=p
  else:lo=p
 m=min(hi,q(.679)) if x>q(.3) else hi
 shift=max(0,min(q(.1),(m*w0-u)/(q(13.34)*m-w0)))
 J=u-2*shift*w0+q(13.34)*shift**2
 qo=min(u*hinge(m)/m**2,J*hinge(m)/(m-shift)**2)
 if x>q(.30):qo=min(qo,q(.679)*hinge(q(.679))-l*hinge(l))
 var=m*u-2*shift*(m*w0-u)+shift**2*(m*q(13.34)-w0)-un**2/(1-l*l)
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
  if a>=.45:return 2-25/(4*(k+2))
  C=1+v/(m-q(.24)) if v>=q(.24) else m/(m-v)
  return 2*C-(4*C+1)**2/(4*(k+2*C))
 J=fun(l)
 if a>=.24:J+=(t-l)*(fun(h)-fun(l))/(h-l)
 G0=q(.130)*u*u*g*(3*mid-2*t)/mid**3 if a>=.45 else 0*o
 tao=[o,t,u,t*u,u*u*gp,u*g,2*t*t*u,t**2*u,t*g,u*ratio,t*u*ratio,t**2*u*ratio,ratio,J*qo,o*qo,t*g*u,t**2*g*u,t**3*g*u,u*qo,t*u*qo,t*t*u*qo,t*(t-e),t*(t-x),G0,2*t*G0,t*t*G0]
 return fx(np.array([controls(f,l,h,10) for f in tao],object),1)[:,None,:,None]

def pair(b0,b1,x0,x1,l,h):
 if b0==1:return (0,0,0)
 l,h,x=row(l,h,x1)
 z=q(.2)+q(.73)*q(b0);zu=q(.2)+q(.73)*q(b1)
 if x*zu<q(.075):return None
 vm=q(.075)-zu*h;vp=q(.20)-z*l
 if x<l: vp=min(vp,-z*(l-x)*(1-l*l)/(1-2*l*l+l*x))
 cap=q(1.323)-z*z-max(0,-vp)**2/(1-l*l)
 if cap<0 or vm>vp:return None
 return fix(vm),fix(vp)+1,fix(cap)+2

def vals(i,rv,Bv,Av,b0,b1,l,h,price,x0,x1,pair0):
 pure=b0==1;active=x1<=.20

 rho=int(i<=1)
 v1,y0,yy,nu,v,v2,p,pp,hh,j,c,p0,p1,h0,j0,c0=rv
 r,om,r1,r2,r3,dr,dr2,dr3,eta,etad,ea=Bv
 _,T,u,ut,u2gp,ug,ut22,ut2,tg,ur,utr,ut2r,ratio,joff,off,utg,ut2g,ut3g,uo,uto,ut2o,vp0,vm0,G0,G1,G2=Av
 vm,vp,cap=pair0
 X0,X1=row(x0,x1)
 var=geometry(x0,x1,l,h)[2]
 def D0(t):return -q(.1)*min(t,q(.22))-q(.08)*min(q(.08),max(0,t-q(.22)))
 maxB=q(.20)
 ll=q(l)
 if ll>X1:
  rv0=(X1-ll**3)/(1-2*ll**2+ll*X1)
  zl=q(.2)+q(.73)*q(b0)
  if pure:zl=q(.93)+q(.03)*max(0,min(1,(X0-q(.22))/q(.16)))
  maxB=min(maxB,2*rv0/zl/(1+(ll-rv0)**2/(1-ll**2)))
 for c1 in [.15,.16,.17,.175,.18,.185,.19,.195,.20]:
  if (X1-q(l)**3)**2*4<=q(c1)**2*(1-q(l)**2)**3 or c1==.2:
   maxB=min(maxB,q(c1));break
 if maxB<q(.15):
  yield N;return
 
 bl=q(.15)
 us=q(.177)
 def hiD(m):return D0(X0)+q(.90)*us**2+(q(.1021)-q(1.8)*us)*m
 loD=D0(X1)+max(-q(.026),q(.1021)*maxB-q(1.174)*maxB**2)
 edges=[(maxB,loD),(maxB,hiD(maxB)),(bl,hiD(bl))] if l>=.40 and i>=2 else [(maxB,loD),(maxB,D0(X0)-q(.004))]
 for bm,DD in edges:
  d=fix(bm if i<7 else bm/q(.58))
  sc=mul(d,T)
  err=price
  C=fix(min(q(2.4),q(1.75)+q(4.38)*(1-q(b1))))-mul(dr3,c+mul(c0,sc))-err
  V=mul(p,r1)+mul(pp,r2)+mul(mul(p0,r1)+mul(p1,r2),sc)-(ea if i<3 else 0)
  if active:V-=mul(fix(.00593),mul(r3,v2))
  L0=mul(hh,dr)+mul(j,dr2)+mul(mul(h0,dr)+mul(j0,dr2),sc)-mul(v1,etad)
  E=mul(fix(.30 if x1<=.22 else .24 if x1<=.30 else 0),mul(v,r))
  H0=mul(y0,r)+mul(yy,N-r)-fix(.045 if active else .035)+om-mul(v1,eta)
 
  vd=mul(v,fix(DD))
  A=V+(1 if i<3 else -1)*mul(r1,vd)
  L=L0+mul(dr,vd)
  H=H0+mul(r,vd)
  assert C.min()>N//100
  for qp in [0,1]:
   HA=H-mul(nu,tg+qp*off); FF=3*HA+2*mul(nu,ratio)-err
   D=mul(u+ut22,H)+mul(nu,u2gp+2*ut2r-(utg+2*ut3g)-qp*(uo+2*ut2o)+G2)-err
   B=4*(mul(ut,H)+mul(nu,utr-ut2g-qp*uto))-rho*mul(nu,ug)+mul(nu,G1)
   AA=A+2*(mul(u,H)+mul(nu,ur-utg-qp*uo))+mul(nu,qp*joff+G0)-err
   assert min(FF.min(),D.min())>N//200
   yield min(HA.min()-err,D.min(),C.min())
   B1=B+mul(vp0,E);B0=B+mul(vm0,E)
   cc=0 if pure else np.maximum(0,-(B1*(vp/N)/D+L/C)/(2*((vp/N)**2/D+1/C+(cap/N)/FF)))
   if not pure:
    if vp+vm<0:cc=np.minimum(cc,((B1+B0)*.5)*N/(-vp-vm))
    cc=np.maximum(0,np.rint(cc)).astype('int64')
    assert cc.min()>=0 and cc.max()<2*N
   mm=np.maximum(abs(B1+2*mul(cc,vp)),abs(B0+2*mul(cc,vm)))+err+3
   val=AA-cost(mm,D)-(0 if pure else cost(abs(L+2*cc)+err,C))-1-(mul(cc,cc)*cap+(mul(abs(E)+err,abs(E)+err)*var)//4)//FF-350
   yield val.min()
tt=[0,.05,.10,.14,.17,.20,.24,.27,.30,.32,.34,.36,.38,.40,.42,.44,.45,.46,.47,.48,.49,.50,.51,.52,.53,.54,.55,.56,.57,.58,.60,.61,.62,.625,.63,.635,.64,.645,.65,.66,.67,.679,.70,.73]
xx=[.06,.12,.15,.17,.18,.19,.20,.22,.24,.26,.27,.28,.29,.295,.30,.32,.34,.36,.38]
def run(bs):
 for b0,b1 in bs:
  if b0==1:
   bv=np.zeros((11,1,1,1),np.int64)
   bv[0]=bv[2]=bv[4]=N;price=2200
  else:
   for step in [25,15,10,5,3,1]:
    bv,price=beta_lift(b0,b1,step)
    price=2*price+3000
    if price<(70000 if b0>=.94 else 400000 if b0>.72 else 1500000):break
  for x0,x1 in zip(xx,xx[1:]):
   if x1>.22 and b0<1:break
   out=[]
   for l,h in zip(tt,tt[1:]):
    if x0>=.3 and l>=.679:continue
    if geometry(x0,x1,l,h) is None:continue
    pair0=pair(b0,b1,x0,x1,l,h)
    if pair0 is None:continue
    av=vec(x0,x1,l,h)
    for i,rv in rad(.4 if h<=.4 else .54 if h<=.54 else .73):
     v=min(vals(i,rv,bv,av,b0,b1,l,h,price,x0,x1,pair0))
     out.append((v/N,l,h,i))
   if out:
    a=min(out)
    print(b0,b1,x1,float(a[0]),a[1:],flush=True)
    assert a[0]>0
bb=[.18,.64,.78,.86,.90,.94,.97,.99,1]
if __name__=='__main__':run(list(zip(bb,bb[1:]))+[(1,1)])
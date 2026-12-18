# T161 moving-cutoff derivative. Run beside T159 and T160.
from pathlib import Path
exec(Path(__file__.replace("161.py","160.py")).read_text().replace('__file__.replace(\'160.py\',\'159.py\')','__file__.replace(\'161.py\',\'159.py\')').split('def run(bs):')[0])
def beta(b0,b1,sm=False):
 l,h=row(b0,b1)
 G=q(.18)+q(.40)*w+q(.30)*w**4
 r=w*w*(1+G*(1-w));dr=r.diff(w)/q(.73)
 et=q(.2)*r*(1-r)*(1-q(.4)*r**5)
 om=q(2.4)*(q(.197)+q(.73)*w)*q(.73)*(1-w)
 B=[r,om,r,r*(1-r),r*r,dr,dr*r,dr**2,et,et.diff(w)/q(.73),et]
 return np.array([controls(f,l,h,50) for f in B],object)
def small():
 bb=[0,.2,.38,.5,.55,.6,.64,.67,.69,.70]
 for b0,b1 in zip(bb,bb[1:]):
  bv=fx(beta(b0,b1),7)[:,:,None,None]
  r,om,r1,r2,r3,dr,dr2,dr3,eta,etad,ea=bv
  out=[]
  for i,rv in rad(.708):
   v1,y0,yy,nu,v,v2,p,pp,hh,j,c,p0,p1,h0,j0,c0=rv
   d=fix((q(.2) if i<7 else QQ(10,29))*q(.708))
   err=2500
   C=fix(2.4)-mul(dr3,c+mul(c0,d))-err
   assert C.min()>fix(.2)
   V=mul(p,r1)+mul(pp,r2)+mul(mul(p0,r1)+mul(p1,r2),d)-(ea if i<3 else 0)
   L0=mul(hh,dr)+mul(j,dr2)+mul(mul(h0,dr)+mul(j0,dr2),d)-mul(v1,etad)
   E=mul(fix(.24),mul(v,r))+err
   H0=mul(y0,r)+mul(yy,N-r)-fix(.035)+om-mul(v1,eta)-mul(nu,fix(.137))
   for DD in [-.056,-.026]:
    vd=mul(v,fix(DD))
    A=V+(1 if i<3 else -1)*mul(r1,vd)-err
    L=abs(L0+mul(dr,vd))+err
    H=H0+mul(r,vd)-err
    u=max(abs(q(b0)-q(.5)),abs(q(b1)-q(.5)))
    g=fix(q(.76)*q(2.4)*u)+1
    f=fix(q(.76)**2*q(2.4)*u**2)+1
    OH=fix(.34656)+4+mul(f,fix(2.4)-C)*N//C+20
    EH=E+mul(g,L)*N//C+20
    H=H-mul(OH,fix(.126))-2
    assert min(H.min(),C.min())>fix(.005)
    score=A+mul(H,fix(.392))-cost(L,C)-1-mul(EH,EH)*fix(.126)//mul(fix(.8),H)-200
    out.append((min(score.min(),H.min(),C.min())/N,i))
  assert min(out)[0]>0; print("small",b0,b1,min(out))

def lowx(t):return q(.10)*min(q(.22),t)+q(.08)*min(q(.08),max(0,t-q(.22)))
def zx(t):
 u=(t-q(.22))/q(.16)
 return q(.73)+q(.03)*u*(q(1.35)-q(.35)*u)
def kx(t):
 u=(t-q(.22))/q(.16)
 return q(.09)/q(.16)*(q(1.35)-q(.70)*u)
def rt(L):
 h=int(np.ceil(np.sqrt(float(L))*100000))
 if h<0:h=0
 while QQ(h,100000)**2<L:h+=1
 return QQ(h,100000)
@lru_cache(None)
def vec1(a,b,m):
 l,h=row(a,b)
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
 G0=q(1)*u*u*g*(3*mid-2*t)/mid**3 if a>=.45 else 0*o
 tao=[t,u,t*u,u*u*gp,u*g,2*t*t*u,t**2*u,t*g,u*ratio,t*u*ratio,t**2*u*ratio,ratio,J/4,t*g*u,t**2*g*u,t**3*g*u,t*t,G0,2*t*G0,t*t*G0]
 return fx(np.array([controls(f,l,h,10) for f in tao],object),1)[:,None,:,None]
@lru_cache(None)
def envelope(b0,b1,x0,x1,l,h,a0=.075,a1=.2,M=1.323,blo=.15,bhi=.20):
 b0,b1,x0,x1,l,h,a0,a1,M,blo,bhi=row(b0,b1,x0,x1,l,h,a0,a1,M,blo,bhi)
 z=q(.2)+zx(x0)*b0; zz=q(.2)+zx(x1)*b1
 if z*z>M:return
 u=x1-l**3; un=max(0,x0-h**3); wf=1-l*l; wl=1-h*h
 if u<0 or u*u<q(.25)*blo**2*wl**3:return
 if l>x1:
  rv0=u/(1-2*l*l+l*x1)
  a1=min(a1,zz*rv0)
  bhi=min(bhi,2*rv0/z/(1+(l-rv0)**2/wf))
 if bhi<blo:return
 a0=max(a0,blo/2)
 a1=min(a1,bhi,zz*x1)
 if a1<a0:return
 bhi=min(bhi,2*a1/(z*z))
 if bhi<blo:return
 M=min(M,2*a1/blo,q(2.0292)-q(4.4)*a0,q(2.815)-q(8.9)*a0)
 ym=a0-zz*h;yp=a1-z*l
 if x1<l:yp=min(yp,-z*(l-x1)*(1-l*l)/(1-2*l*l+l*x1))
 dn=yp if yp<0 else (ym if ym>0 else 0)
 cap=M-z*z-dn*dn/wf
 if cap<0 or ym>yp:return
 if z>=q(.88):
  # R200 guard
  L0=x0*M*M-a1*z*(3*M-2*z*z)
  if L0>0 and L0*L0*(M-a1*a1)>(M-2*a1*a1)**2*(M-z*z)**3:return
 a0=max(a0,blo*(z*z+dn*dn/wf)/2)
 if a0>a1:return
 if M<=a1*a1:return
 c=(z-a1*min(q(.73),q(.708)))/(M-a1*a1)
 maxp=q(.708)
 if c>0 and c*a1<q(.15):
  for _ in range(2):
   if c*a1>q(.15):break
   d=1-2*c*z+M*c*c
   if d<0:return
   maxp=min(maxp,c*a1+rt(d));c=(z-a1*maxp)/(M-a1*a1)
 if l>maxp:return
 if h<q(.4) and z>q(.93):
  h2=M-a0*a0;zl=(z-a1*h)/rt(wf)
  xl=max(0,un)/(wf*rt(wf))
  L0=xl*h2*h2-a1*zl*(3*h2-2*zl*zl)
  if h2<zl*zl or (L0>0 and L0*L0*(h2-a1*a1)>(h2-2*a1*a1)**2*(h2-zl*zl)**3):return
 tr=zz/a0-l
 if tr<=0:return
 def too(p):
  if p**3>u:return True
  if tr<=p:return True
  if p*tr<wl:return False
  return (u-p**3)*(tr-p)<max(0,wl-p*p)**2 or (u-p**3)**2<q(.25)*blo**2*max(0,wl-p*p)**3
 hi=max(q(.241),maxp);lo=q(.24001)
 for _ in range(10):
  p=(lo+hi)/2
  if too(p): hi=p
  else:lo=p
 m=max(q(.241),QQ(int(hi*1000)+1,1000))
 e=0 if m*tr<=wl else max(0,min(q(.15),(m*wl-u)/(m*tr-wl)))
 J=u-2*e*wl+e**2*tr
 qo=min(u*hinge(m)/m**2,J*hinge(m)/(m-e)**2)
 # Always true at maxp≥x^{1/3}, or via first-moment projection guard.
 if maxp<q(.708):qo=min(qo,maxp*hinge(maxp)-l*hinge(l))
 var=m*u-2*e*(m*wl-u)+e*e*(m*tr-wl)-un**2/wf
 if var<0 or qo<0:return
 mm=min(q(.20),q(1.021)*bhi)
 loD=max(-q(.026),(q(.107)*mm**2+q(.214)*a0*bhi-q(1.318)*bhi*mm)/q(.9607)+q(.1)*mm)-lowx(x1)
 def hi(b):return q(1.114)*q(.177)**2+(q(.0983)+q(.218)*a1-q(2.228)*q(.177))*b-lowx(x0)
 hiD=hi(bhi);hD=hi(blo)
 edges=[(bhi,loD),(bhi,hiD),(blo,hD)]
 eta0=max(0,(z-a1*h)*un/wf-a1*wf)
 eta1=min(rt(var*cap),(zz-a0*l)*u/wl-a0*wl)
 if eta0>eta1:return
 return m,qo,var,cap,ym,yp,edges,eta0,eta1

def sqr(u):
 assert np.max(abs(u))<=20*N
 return u*u//N
def div(u,v):
 assert np.max(abs(u))<=20*N and np.min(v)>0
 return u*N//v
@lru_cache(None)
def bounds(b0,b1,x0,x1):
 bl,bh,x0,x1=row(b0,b1,x0,x1)
 ta=(zx(x0)-q(.73))/q(.03);tb=(zx(x1)-q(.73))/q(.03)
 da=zx(x0)*(1-bh);db=zx(x1)*(1-bl)
 L1=q(1.75)+q(6)*da;L2=q(1.75)+q(6)*db
 F1=min(q(2.4),L1* (1-ta)+q(2.4)*ta)
 F2=max(q(2.4),L2*(1-ta)+q(2.4)*ta)
 if db<=QQ(13,60):
  F1=min(L1*(1-ta)+q(2.4)*ta,L1*(1-tb)+q(2.4)*tb)
  F2=max(L2*(1-ta)+q(2.4)*ta,L2*(1-tb)+q(2.4)*tb)
 if da>=QQ(13,60):F1=F2=q(2.4)
 def den(d):return max(0,d*(q(.65)-3*d)/q(.03))
 def al(u):return fix(u)
 def ah(u):return al(u)+1
 return (al(F1),ah(F2),al(min(den(da),den(db))),ah(den(max(da,min(db,QQ(13,120))))),al(kx(x1)),ah(kx(x0)),al(q(.73)/zx(x1)),ah(q(.73)/zx(x0)),al(bl),ah(bh),al((q(.2)+zx(x0)*bl)*da*min(q(2.4),q(1.75)+3*da)))
def assess(i,Vv,bb,AA0,AAt,Tcell,Xcell,env,debug=False):
 iq=0
 l,h=Tcell;x0,x1=Xcell
 LL,HH=fix(x0),fix(x1)+1
 rho=int(i<2)
 v1,y0,yy,nu,v,v2,p,pp,hh,j,c,p0,p1,h0,j0,c0=Vv
 T,u,ut,u2gp,ug,ut22,ut2,tg,ur,utr,ut2r,ratio,j4,utg,ut2g,ut3g,T2,G0,G1,G2=AAt
 F1,F2,rmin,rmax,ka,kb,fa,fb,bl,bh,om=bb
 Bv,price=AA0
 r,_,r1,r2,r3,dr,dr2,dr3,eta,etad,ea=Bv
 m,qo,var,tcap,ym,yp,edges,eta0,eta1=env
 vc=fix(var)+2;tc=fix(tcap)+2;uc=fix(eta1)+2;uc0=fix(eta0)
 vm=fix(ym);vp=fix(yp)+1
 vo=fix(rt(var))+2
 vmin=T2-mul(T,HH)-5;vmax=T2-mul(T,LL)+5
 vabs=np.maximum(abs(vmin),abs(vmax))
 acoef=mul(vabs,vabs+vo)+5
 if l>=.4:acoef=np.minimum(acoef,mul(fix(1.20),sqr(vabs))+6)
 fcoef=mul(vo,vabs+vo)+5
 if l>=.4:fcoef=np.maximum(fcoef,6*vc+6)
 Q=fix(qo)+2
 ebase=mul(fix(.24),mul(v,r)) if x1<=.30 else 0
 xa=mul(ka,bl)-1;xb=mul(kb,bh)+2
 for bm,DD in edges:
  d=fix(bm if i<7 else bm/q(.58))
  gg=fix(edges[-1][0]/rt(1-q(l)**2))
  sc=mul(d,T)
  err=price
  NN=mul(mul(dr3,c+mul(c0,sc)),mul(fb,fb))+err
  NN=np.maximum(0,NN)
  C=F1-NN
  V=mul(p,r1)+mul(pp,r2)+mul(mul(p0,r1)+mul(p1,r2),sc)-(ea if i<3 else 0)
  L0=mul(hh,dr)+mul(j,dr2)+mul(mul(h0,dr)+mul(j0,dr2),sc)-mul(v1,etad)
  H0=mul(y0,r)+mul(yy,N-r)-fix(.035)+om-mul(v1,eta)
  vd=mul(v,fix(DD))
  A=V+(1 if i<3 else -1)*mul(r1,vd)
  Lin=L0+mul(dr,vd)
  H=H0+mul(r,vd)
  L=mul((fa+fb)//2,Lin)
  le=mul((fb-fa)//2+2,abs(Lin))+err
  if np.min(C)<=N//20: yield -9*N;return
  rL=mul(bl,2*NN)-F2-rmax-3
  rH=mul(bh,2*NN)-F1-rmin+3
  ra=np.minimum(mul(rL,ka),mul(rL,kb))-3
  rb=np.maximum(mul(rH,ka),mul(rH,kb))+3
  ox=(xa+xb)//2;dx=xb-ox
  pl=div(ra,2*C)-2;ph=div(rb,2*C)+2
  rr=(pl+ph)//2;rrd=ph-rr
  mix=mul(sqr(xb)+2,NN)+cost(np.maximum(abs(ra),abs(rb)),C)+4
  ea0=ebase+mul(ox,L)
  eae=err+mul(dx,abs(L))+mul(xb,le)+8
  for qp in [0,1]:
   qoff=Q*qp
   HA=H-mul(nu,tg+qoff)
   FF=3*HA+2*mul(nu,ratio)-err-mul(mix,fcoef)-5
   D=mul(u+ut22,H)+mul(nu,u2gp+2*ut2r-(utg+2*ut3g)-mul(qoff,u+ut22)+mul(gg,G2))-err-mul(mix,acoef)-5
   B=4*(mul(ut,H)+mul(nu,utr-ut2g-mul(qoff,ut)))-rho*mul(nu,ug)+mul(nu,mul(gg,G1))
   AA=A+2*(mul(u,H)+mul(nu,ur-utg-mul(qoff,u)))+mul(nu,mul(qoff,j4)*4+mul(gg,G0))-err
   if min(HA.min()-err,FF.min(),D.min())<=N//1000:
    yield min(HA.min()-err,FF.min(),D.min());continue
   yield min(HA.min()-err,D.min(),C.min())
   # approximate dual tangent, then check only with integers
   vv=(vmin+vmax)/2/N
   pv=rr/N
   Y=vp/N
   W=(ea0+L*pv)
   def tangent(Y,U):
    ad=Y+vv*pv
    cp=-.5*((B+W*vv)*ad/D+L/C+W*(pv*vc+U)/N/FF)/(ad*ad/D+1/C+(tc+2*pv*U+pv*pv*vc)/N/FF)
    return cp
   cp=tangent(Y,0)
   Y=np.where(cp>0,Y,vm/N)
   U=np.where(cp*(W+2*cp*pv)<0,-uc,-uc0)
   cp=tangent(Y,U)
   cp=np.maximum(-N,np.minimum(N,cp))
   assert np.isfinite(cp).all()
   cc=np.rint(cp).astype('int64')
   assert np.max(abs(cc))<=N
   cl=L+2*cc
   E=ea0+mul(rr,cl)
   er=eae+mul(rrd,abs(cl))+mul(le,abs(rr)+rrd)+8
   mag=abs(E)+er
   lin=B+mul(cc,vm+vp)+mul(E,(vmin+vmax)//2)
   dl=mul(abs(cc),vp-vm)+mul(abs(E),(vmax-vmin)//2+2)+mul(er,vabs)+err+16
   def extra0(x):
    hprod=mul(cc,x)-2
    z=sqr(cc)*tc+sqr(abs(x))*vc//4-hprod*np.where(hprod>0,uc0,uc)
    return z//FF+1800
   extra=np.maximum(extra0(E-er),extra0(E+er))
   score=AA-cost(abs(lin)+dl,D)-cost(abs(cl)+le,C)-extra
   yield score.min()
@lru_cache(None)
def bset(b0,b1):
 for step in [50,25,15,10,5,3,1]:
  bv,price=beta_lift(b0,b1,step)
  price=2*price+3000
  if price<(40000 if b0>=.98 else 120000 if b0>=.93 else 200000):break
 return bv,price

bb=[.70,.79,.86,.91,.95,.975,.99,1]
tt=[0,.12,.20,.24,.34,.40,.45,.50,.54,.58,.61,.635,.65,.67,.69,.708]
xx=[.22,.26,.30,.34,.38]
def verify(box):
 i,b0,b1,x0,x1,l,h,al,ah=box
 p=.4 if h<=.4 else .54 if h<=.54 else .60 if h<=.60 else .65 if h<=.65 else .708
 env=envelope(b0,b1,x0,x1,l,h,al,ah)
 if env is None:return N
 bv,err=bset(b0,b1)
 av=vec1(l,h,env[0])
 rv=dict(rad(p))[i]
 qout=N
 for score in assess(i,rv,bounds(b0,b1,x0,x1),(bv,err),av,(l,h),(x0,x1),env,False):
  qout=min(qout,int(score))
  if qout<=0:break
 return qout
def group(arg):
 b0,b1,x0,x1=arg
 stack=[(i,b0,b1,x0,x1,l,h,.075,.2) for l,h in zip(tt,tt[1:]) for i in [0,2,3,7]]
 mn=(N,());cnt=0;only=[0]*8
 while stack:
  box=stack.pop()
  sc=verify(box)
  if sc>0:
   only[box[0]]+=int(sc<N);cnt+=1;mn=min(mn,(sc,box))
   continue
  i,v,w,q0,q1,t,u,a,c=box
  weights=[(w-v)/(.0028 if v>=.9 else .007),(q1-q0)/(.006 if u>.4 else .006),(u-t)/(.022 if u<=.4 else .006),(c-a)/(.013 if u<=.4 and q0>=.30 else .06)]
  k=2*max(range(4),key=weights.__getitem__)+1
  if max(weights)<.018 or cnt>50000:return arg,'FAIL',sc/N,box,cnt,only
  mid=round((box[k]+box[k+1])/2,11)
  stack.append(box[:k+1]+(mid,)+box[k+2:])
  stack.append(box[:k]+(mid,)+box[k+1:])
 return arg,cnt,only,mn[0]/N,mn[1]
def run161(workers=3):
 import multiprocessing as mp
 for p in [.4,.54,.60,.65,.708]:rad(p)
 args=[(b0,b1,x0,x1) for x0,x1 in zip(xx,xx[1:]) for b0,b1 in zip(bb,bb[1:])]
 with mp.get_context("fork").Pool(workers) as pool:
  for z in pool.imap(group,args):print(z,flush=True);assert z[1]!="FAIL"

if __name__=="__main__":
 small()
 run161(3)

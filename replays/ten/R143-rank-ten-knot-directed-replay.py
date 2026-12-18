from fractions import Fraction as F
from math import factorial as fac,comb as binom,gcd,lcm
import numpy as np
def num(x):return x if isinstance(x,P) else P([F(x).numerator],F(x).denominator)
class P:
 def __init__(self,a,n=1):self.a=np.array(a,dtype=object);self.n=n
 def __add__(self,x):
  x=num(x);u=lcm(x.n,self.n);b=np.zeros(max(len(x.a),len(self.a)),dtype=object);b[:len(x.a)]=x.a*(u//x.n);b[:len(self.a)]+=self.a*(u//self.n);return P(b,u)
 def __neg__(self):return P(-self.a,self.n)
 def __sub__(self,x):return self+(-num(x))
 def __rsub__(self,x):return num(x)+(-self)
 def __mul__(self,x):x=num(x);return P(np.convolve(self.a,x.a),x.n*self.n)
 def __pow__(self,j):
  r=num(1)
  for _ in range(j):r=r*self
  return r
 def __truediv__(self,x):return self*F(1,x)
 __rmul__=__mul__
 __radd__=__add__
def grid(n,l,h):
 q=lcm(l.denominator,h.denominator);A=int(l*q);B=int(h*q);u=lcm(*(binom(n,j) for j in range(n+1)))
 v=[q**(n-j)*(u//binom(n,j)) for j in range(n+1)]
 def row(i):
  w=[1,n*A+i*(B-A)]
  for j in range(1,n):
   w.append(((n*A+i*(B-A)-j*(A+B))*w[j]+(n-j+1)*A*B*w[j-1])//(j+1))
  return [x*y for x,y in zip(w,v)]
 return np.array([row(i) for i in range(n+1)],dtype=object)

from functools import lru_cache
N=128;Z=10**192
@lru_cache(None)
def G(l,h):
 g=grid(N,l,h)
 return g*Z//g[0,0]
def lower(A,g):
 assert len(A.a)<=N+1,len(A.a)
 t=A.a*Z//A.n
 return g[:,:len(t)]@t+sum(min(i,0) for i in t)
r=P([0,1]);t=r*r;D=r+3;E=D**12;J=E*E;F0=t*J
R=F('3.172133329552519447744005107223852035369477214469347502255162')
beta=R-9/R
cf=F(1,384)
anchor=F('0.5649667139089184201019305535519995376231925073347194081405560589841954')
@lru_cache(None)
def gf(y):
 series=[(-y*y/2)**i/F(fac(i)) for i in range(850 if y>=4 else 140)]
 pack=lambda x:F(round(10**75*x),10**75)
 return pack(cf*sum(series)),pack(cf*y**10*sum(z/(10+2*i) for i,z in enumerate(series))-anchor) if y!=R else F(0)
gr=gf(R)[0];p=R**9*gr;dstar=F('.341')
@lru_cache(None)
def jet(y):
 g0,W=gf(y);gg=[g0,-y*g0]
 for j in range(2,38):gg.append((-y*gg[-1]-gg[-2])/j)
 pp=num(0)
 for z in gg[::-1]:pp=pp*(r-y)+z
 if y==R:
  cc=P(pp.a*10**100//pp.n,10**100)
  # preserve value, first derivative
  fix=pp-cc
  pp=cc+sum(F(v,fix.n)*R**i for i,v in enumerate(fix.a))+(r-R)*sum(i*F(v,fix.n)*R**(i-1) for i,v in enumerate(fix.a) if i)
 f=r**9*pp
 I=num(0)
 for i,v in enumerate(f.a):
  if v:I+=F(v,f.n*(i+1))*(r**(i+1)-y**(i+1))
 return r*f,W+I
def field(c,k):
 a=num(0);y=num(0)
 for i,x in enumerate(c):
  a+=x*4**i*(r-R)**i*D**(k-i)
  if i:y+=x*4**i*i*(R+3)*(r-R)**(i-1)*D**(k-i-1)
 return a,y
factor=fac(8)*lcm(*(binom(8,j) for j in range(9)))
def mat():
 cc=[]
 for i in range(9):
  y=num(1)
  for j in range(9):
   if i!=j:y=y*P([-j,1-j])/(i-j)
  cc.append([factor*F(z,y.n)/binom(8,j) for j,z in enumerate(y.a)])
 M=np.array(cc,dtype=object).T
 assert all(x.denominator==1 for x in M.flat)
 return np.array([[int(x) for x in row] for row in M],dtype=object)
B=mat()
def proof(v,k=0):
 if min(v)>=0:return k
 if k>14 or min(v[0],v[-1])<0:return 99
 l=[v[0]];r=[v[-1]]
 while len(v)>1:
  v=[(x+y)//2 for x,y in zip(v,v[1:])];l.append(v[0]);r.append(v[-1])
 return max(proof(l,k+1),proof(r[::-1],k+1))
def rect(tbl,k=0):
 depth=0
 for i in np.nonzero(np.min(tbl,axis=0)<0)[0]:
  lev=proof(list(tbl[:,i]))
  if lev>14:break
  depth=max(depth,lev)
 else:return depth,k
 if k>=6:return 99,k
 l=[tbl[:,0]];r=[tbl[:,-1]]
 while tbl.shape[1]>1:
  tbl=(tbl[:,1:]+tbl[:,:-1])//2;l.append(tbl[:,0]);r.append(tbl[:,-1])
 a,c=rect(np.stack(l,axis=1),k+1);b,d=rect(np.stack(r[::-1],axis=1),k+1)
 return max(a,b),max(c,d)
def verify(row,which=0):
 (b0,h,b1,om0,bx),a,c=row
 b0,h,b1,om0=[F(str(x)) for x in (b0,h,b1,om0)]
 bx=F(str(bx));knot=not b0
 if not b0:b0=F('.3332')
 n=10;d=9;mu=F('.7');ze=F('.76');price=F('.0378')
 J0=R**2-b0*R+1
 Um0=ze+n*(R-ze)/J0
 Um1=n*(R-ze)*R/J0**2
 c=[F(x,10**17) for x in c]
 a=[F(x,10**12) for x in a]
 assert len(c)==58 and len(a)==43
 w2,w1,theta=c[-3:];lam=a[-1];alpha=a[-2]
 def tap(c,k):
  return field(list(np.convolve(c,[binom(k,i)*F(-1,4)**i for i in range(k+1)])),12)
 phi,dp=field([0]+a[:9],12)
 Ps,Ps1=field([0]+a[9:16],12)
 Py,Py1=tap(a[16:23],5)
 Pi,Pi1=tap(a[23:29],3);Si,Si1=tap(a[29:35],4);Zi,Zi1=tap(a[35:41],6)
 Y,Y1=field(c[:16],24);eta,e1=field(c[16:32],24)
 v,v1=field(c[32:43],24);w,w1d=field(c[43:55],24)
 C=a[0]*4/(R+3)/p if knot else 1
 assert not knot or (c[0]==c[32]==c[33]==0 and beta+(b1-beta)*c[1]*4/(R+3)/p<dstar)
 assert 0<theta<1 and 0<2*C-1<F('1.3')
 assert max(map(abs,c))<100 and max(map(abs,a[:-1]))<100 and 2<lam<100
 vpoly=field(c[34:43] if knot else c[32:43],24)[0]
 delta=(b1-b0)**2/4
 angprice=lam*alpha**2*F('.553099')*F(14,40)*price
 angpen=F(14,24)*lam/(lam-1)
 us=[r-j*(r-h) for j in range(9)]
 pts=[]
 if knot:
  pts=[(h,F('2.6'),F('2.1')),(R,F('2.6'),R),(R,F('3.5'),R)]
 else:pts=[(h,F(5,2),F(2)),(F(5,2),F(7,2),F(3))]
 for y in range(4,20):pts.append((F(y)-F(1,2),min(F(y)+F(1,2),F('19.3')),F(y)))
 bad=[];depth=0;rd=0;vm=0;count=0
 # precompute radial, phase, K-dependent drift pieces
 common=[]
 for j,u in enumerate(us):
  diff=r-u
  common.append((phi+diff*Pi,dp+diff*Pi1+Pi, Ps+diff*Si,Ps1+diff*Si1+Si,Py+diff*Zi,Py1+diff*Zi1+Zi))
 Rs=[]
 for b in (b0,b1):
  KK=[]
  for K,el in [(0,F(1,8)),(F(1,36),F(17,144)),(F(1,12),F(1,9)),(1,F(1,9))]:
   aa=[]
   for j,u in enumerate(us):
    H=u-b;g=t-u**2;A=t*(1-b*u)+(t-n)*u**2
    M=lambda f,df:A*f-r*g*df
    T=(r-R)**2+r-u if knot else num(1)
    PH,PHr,PS,PSr,PY,PYr=common[j]
    grad=lambda p0,p1:t*g*((p0-r*K*H*p1)**2+u**2*H**2*K*(1-K)*p1**2)
    angvel=grad(PHr,Pi)/48+angpen*2*n*grad(PSr-u*PY,Si)/mu
    div=u*(PH+2*n*PS-E*R**3*(b-beta)*a[16]+r*(d*u-t*H)*PY)+g*(2*r*PY+t*PYr-r*t*K*H*Zi)
    A0=u*(M(Y,Y1)+(r-u)*M(eta,e1)+(r-u)**2*M(w,w1d)+g*(t*K*H-r)*(eta+2*(r-u)*w)-F0*T/F(10**6))-theta*t*angvel
    A1=u*(t*v*(el*u*(H**2-delta)-H)-r*v1*K*H*g)+u*F0*(1-theta*angprice*(g+(u-R)**2+(2*bx*(u-Um0-Um1*(b-b0))+bx**2)/(n*price)))
    aa.append((A0,A1,div))
   KK.append(aa)
  Rs.append(KK)
 for it,(l,m,y) in enumerate(pts):
  if which and it+1!=which:continue
  L,W=jet(y)
  appr=(y==R)
  g=G(l,m) if appr else grid(N,l,m)
  mv=min(lower(vpoly-J/F(10**5),G(l,m)));vm=min(vm,mv)
  for ib,b in enumerate((b0,b1)):
   d0=beta+(b-beta)*c[1]*4/(R+3)/p if knot else b+w1+(b-beta)*w2
   diff0=-alpha*E*((1-b*ze)*(W-L/n+R*p/n)+ze*R**2*p/n);diff1=alpha*E*ze*L*t/n
   Fs=[u*diff0+diff1 for u in us]
   vals=[]
   for om in (om0,):
    cost=2*om0*om-om0**2
    poly=F0*(-p+d0*W+(dstar-d0)*om+(F(3,2)-theta)*cost+theta*(2*om*C*W-W**2))
    vals.append([u**2*(poly+2*t*theta*E*common[j][0]*(W-om)) for j,u in enumerate(us)])
   for kk in range(4):
    base=[A0+L*A1-t*theta*angpen*(div+Fs[j])**2/(1-mu) for j,(A0,A1,div) in enumerate(Rs[ib][kk])]
    for im,val in enumerate(vals):
     parts=[o+u for o,u in zip(base,val)]
     lo=np.array([list(o.a*Z//o.n)+[0]*(N+1-len(o.a)) for o in parts],dtype=object)
     cc=B@lo+np.sum(np.minimum(B,0),axis=1)[:,None]
     zz=cc@g.T
     if appr:zz+=np.sum(np.minimum(cc,0),axis=1)[:,None]
     if knot and y==R and not im:zz[0,:2]=0
     count+=zz.shape[1]
     for piece in [zz]:
      lev,k=rect(piece)
      if lev>14:bad.append((it,ib,im,kk))
      else:depth=max(depth,lev);rd=max(rd,k)
  print(it,bad[:1],depth,rd,bool(vm),flush=True)
 print(row[0],len(bad),bad[:1],bool(vm),depth,rd,count,flush=True)
 return (not bad) and (vm==0)

row= [[0, 2.27, 0.341, 0, 0], [881414900892, -124932726303, -471190463068, 57462329154, 164910735127, 49669359772, -120237258488, 46707816273, -5733851389, -32450311636, 14400162626, -4645598239, 2962815453, -1399630372, 260043056, -11161377, -690005173, 1466034188, -5206952159, 4217993226, -552442054, -650583669, 183892835, -29455483764, -84218408007, -25575186011, 208454306313, -128075149229, 21760755096, 997791821, 5094951093, -4129821792, 1566214385, -718504640, 154615657, -688874691, -635737473, 1101616137, -901001968, 381667585, -57757112, 91870404945, 15079388572115], [0, 28346021041814947, 2671154842513862, -34155307461649064, -18153967435709476, 28565876980608028, 23855255937712508, -13286659026527372, -19541593583231121, 2100621067632831, 14587380037313399, -3810942834824388, -5111928348724694, 3577370663020747, -874743920561913, 76989984037448, 1076079406532320, 5812232292470051, -2085307563694711, -10124316114726294, 4683490327803512, 4473286664257158, 3250189425723126, -8653945527160524, -4664437067835374, 20526002479612466, -21114905068256086, 11304480486395970, -3383601667982764, 512211728187888, -22148482547788, -1833459609831, 0, 0, 30000000000000, 0, 0, 0, 0, 0, 0, 0, 0, 296063081784619, 241642732001924, -232036054445420, 646709866391277, 74507565281662, -2174423493892127, 2087886085533768, -114544391058566, -818962168372920, 501974011574445, -123027353187039, 11245844581018, 0, 0, 65932796468696850]]

assert verify(row)


import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'vendor'))
from gmpy2 import mpq as F, mpz
from math import factorial as fac,comb as binom,gcd,lcm
import numpy as np
def num(x):return x if isinstance(x,P) else P([F(x).numerator],F(x).denominator)
class P:
 def __init__(self,a,n=1):self.a=np.array([mpz(v) for v in a],dtype=object);self.n=mpz(n)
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
def Bv(G,A):assert len(A.a)<=97;return G[:,:len(A.a)]@A.a

cstar=F('.79788456080286535587989211986876373695171726233')
from functools import lru_cache
from math import prod
@lru_cache(None)
def intervals(n,y):
 # L and T polynomial recurrences; short alternating Taylor for density at scalar center via half-power or direct
 A=(cstar if n%2 else F(1))/prod(range(n-2,0,-2))
 m=10**121
 if y>=14: # each r>=13.5, use analytic tail bound only
  return num(0),num(0)
 series=[F((-y*y)**i,2**i*fac(i)) for i in range(561)]
 L0=F(round(m*(A*y**n*sum(series))),m)
 T0=F(round(m*(1-A*y**n*sum(z/(n+2*i) for i,z in enumerate(series)))),m)
 ll=[F(0),F(0),L0];tt=[T0]
 for j in range(32):
  tt.append(-(ll[-1]+j*tt[-1])/(y*(j+1)))
  ll.append(((n-j-y*y)*ll[-1]-2*y*ll[-2]-ll[-3])/(y*(j+1)))
 def pack(a):
  o=num(0)
  for z in a[::-1]:o=o*(r-y)+z
  return o
 return pack(ll[2:]),pack(tt)
r=P([0,1]);t=r*r;J=(r+4)**14;rJ=r**3*J
def field(A):
 x=num(0);dx=num(0);ddx=num(0)
 for i,a in enumerate(A):
  x+=a*4**i*(r-F(9,2))**i*(r+4)**(14-i)
  if i:
   dx+=a*4**(i-1)*34*i*(r-F(9,2))**(i-1)*(r+4)**(13-i)
   if i>1:ddx+=a*4**(i-1)*34*i*(r+4)**(12-i)*((i-1)*(r-F(9,2))**(i-2)*(r+4)-(i+1)*(r-F(9,2))**(i-1))
   else:ddx+=-68*a*(r+4)**11
 return x,dx,ddx
lag=[]
for i in range(5):
 y=num(1)
 for j in range(5):
  if j!=i:y=y*P([-j,1-j])/(i-j)
 lag.append([F(z,y.n) for z in y.a])
def trans(x):return [sum(a[i]*b for a,b in zip(lag,x)) for i in range(5)]
def fields(n,b0,b1,h,et,price,zeta,lam,ang0,p):
 et,price=F(str(et)),F(str(price))
 b0,b1,h=map(lambda z:F(str(z)),[b0,b1,h]);p=[F(x,10**14) for x in p]
 M=13;assert len(p)==54;w,w1,_=field(p[32:43]);theta=p[-5]
 assert theta>=0 and theta<=4
 Y,Y1,_=field(p[:M]);f,f1,_=field(p[M:2*M]);v,v1,v2=field(p[2*M:2*M+6]);k,t0,wt,da=p[-4:]
 assert k>=0 and t0>=0 and wt>=0
 delta=(b1-b0)**2/4
 Qs=[]
 for b in [b0,b1]:
  assert abs(b-da)<2
  d=n-1;H0=F('.54716683')-(b-da)*F('.41928127')
  Y0=Y-(b-b0)*k*J
  for K in [F(0),F(1,2*d),F(1)]:
   ell=max((1-2*K)/(d-1),F(1,d));X0=[];X1=[]
   for j in range(5):
    u=h+j*(r-h);H=u-b;G=t-u*u
    M0=lambda y,z:r*((t*(1-b*u)+(t-n)*u*u)*y-r*G*z)
    X0.append(-rJ*u*H0+M0(Y0,Y1)+(r-u)**2*M0(w,w1)+2*(r-u)*G*(r**3*K*H-t)*w+(4-u)*M0(f,f1)+r**3*K*H*G*f-delta*u*rJ*k-rJ/F(10**6))
    pA,pa,pd=p[-11:-8];du=2/uc-u/uc**2+2*(u-uc)**2/(b1*ub**2)
    X1.append(rJ*(1-pA-pa*(u-uc)-pd*(du-F('.4')))+r**3*(v*(ell*u*(H*H-delta)-H)+t0*J*(G-d*(1-b*u/2))+wt*J*(F(str(U[n]))*b/F(str(B[n]))-u))+u*(t*(d-t+b*u)*v1+G*(r*v2-v1)))
   Qs.append((trans(X0),trans(X1),trans([-rJ*(b-da)*(h+i*(r-h)) for i in range(5)])))
 return Qs,[f,v]
@lru_cache(None)
def gc(l,h):return grid(96,l,h)
def verify(n,b0,b1,h,et,price,zeta,lam,ang0,p):
 Z=10**24
 B[n]=b0;U[n]=0;R[n]=[13.3,14.5,15.6,16.7,17.7,18.7,19.6,20.6,21.4,22.3,23.1,23.9,24.7,25.5,26.3,27,27.7,28.4,29.1,29.8,30.5,31.1,31.8,32.4,33.1,33.7,34.3,34.9][n-7];assert p[-2]==0
 Qs,stored=fields(n,b0,b1,h,et,price,zeta,lam,ang0,p)
 theta=F(p[-5],10**14);ax,bx,*poly,c0,alpha=[F(str(x)) for x in ang0]
 zeta=F(str(zeta));lam=F(str(lam));h0=F(str(h));et=F(str(et));price=F(str(price))
 ps,py=poly[7:12],poly[12:17];poly=poly[:7];assert len(py)==5
 C=F(n+4,2*(n+2))*lam/(lam-1)
 assert theta>=F(1,10)
 mu=F(".35")
 A=F(0)
 D=(r+4)**6;Dr=D*(r+4)
 Vx=sum(c*4**j*(r-F('4.5'))**j*(r+4)**(6-j) for j,c in enumerate(poly))
 Vp=sum(c*j*34*4**(j-1)*(r-F('4.5'))**(j-1)*(r+4)**(6-j) for j,c in enumerate(poly) if j)*r
 def pl(a):return sum(c*4**j*(r-F("4.5"))**j*(r+4)**(6-j) for j,c in enumerate(a))
 def dr(a):return sum(c*34*j*4**(j-1)*(r-F("4.5"))**(j-1)*(r+4)**(5-j) for j,c in enumerate(a) if j)
 Yx=pl([0]+ps);Yp=dr([0]+ps);Py=pl(py);Pdy=dr(py)
 Ru=r*(n-3-t)*Py-t*Pdy
 Rv=2*r*Py+t*Pdy
 yh=F(p[-1],10**14)
 us=[h0+j*(r-h0) for j in range(5)];z=F('4.4')
 J3=[(r-u)*(1+r*(u*u-(h0+2*z)*u+2*h0*z+z*z)/(h0*z*z)) for u in us]
 Au,Aj,Ai=[trans([r**3*theta*x for x in G0]) for G0 in [us,J3,[num(1)]*5]]
 bad=[];minv=[10**60]*5;RR=R[n]
 for y in range(2,42):
  a=max(F(str(h)),y-F(1,2));b=min(F(str(RR)),y+F(1,2));l0=(a+b)/2
  if b<=a:continue
  g,tail=intervals(n,y)
  G=np.vstack([gc(a,l0),gc(l0,b)]) if y>0 else gc(a,b)
  T=Bv(G,rJ);V=Bv(G,J)
  for j,f in enumerate(stored):minv[j]=min(minv[j],min((Bv(G,f)*Z)//(V*f.n)))
  W=F('.41928127')-tail;f=W-g/n+F('.54716683')*et
  ph=Vx+D*(ax*W+bx*g);dph=Vp+Dr*g*(ax+bx*(n-t))
  grad=dph**2/(4*(n+2));bt=alpha*zeta*g/n
  def build(s):return Bv(G,s)*Z//(T*s.n)
  for q,(X0,X1,X2) in enumerate(Qs):
   if q%3==0:
    angs=[];B0=F(str(b0 if q==0 else b1))
    diff=ph-D*(c0+alpha*(1-zeta*B0)*f)+2*n*Yx+B0*r*t*Py
    Rw=Rv+bt*D
    om0=max(F(0),(F(str(b0))-F('.42131'))*F('.29'))
    penalty=[]
    for u,jj in zip(us,J3):
     ua=diff+Ru*u
     hq=((u*ua**2+2*t*ua*Rw+t*Rw**2*(u+jj))/(1-mu)+2*n*t*((t-u*u)*(u*Py**2-2*Py*Yp)+jj*Yp**2)/mu)
     penalty.append(r**3*theta*((r+4)**2*C*hq+grad*jj))
    costs=trans(penalty)
    for omega in [om0,F('.00838')]:
     Q=(2*ph-D*(W-omega))*D*(W-omega)*(r+4)**2+J*omega*(F('.42130')+F('1.5')*omega-B0+yh)/theta-J*F(3,8)*(F(".00838")-om0)**2/theta
     angs.append([build(A0*Q-pen) for A0,pen in zip(Au,costs)])
   aa=[[],[]]
   for j,(p0,p1,p2) in enumerate(zip(X0,X1,X2)):
    P0=p0+g*p1+tail*p2
    v=(Bv(G,P0)*Z)//(T*P0.n)
    for i in range(2):aa[i].append(v+angs[i][j])
   aa=[np.hstack([x,y]) for x,y in zip(*aa)]
   for i,poly in enumerate(zip(*aa)):
    v12=[12*x//binom(4,j) for j,x in enumerate(poly)]
    m,k=pos(v12,0)
    minv[2]=min(minv[2],m//12);minv[3]=min(minv[3],-k)
    if m<=0:bad.append((y,q,i,[float(z)/Z for z in poly]))
 print(n,b0,b1,h,[float(x)/Z for x in minv[:3]],-minv[3],bad[:1],flush=True)
 assert not bad and minv[1]>15*10**18 and minv[2]>10**19 and -minv[3]<=12
 return bad

B={};R={};U={}
def pos(v,k):
 m=min(v)
 if m>12*10**19 or k==12 or v[0]<=0 or v[-1]<=0:return m,k
 l=[v[0]];r=[v[-1]]
 while len(v)>1:
  v=[(x+y)//2 for x,y in zip(v,v[1:])];l.append(v[0]);r.append(v[-1])
 a,i=pos(l,k+1);b,j=pos(r[::-1],k+1);return min(a,b),max(i,j)

def check(n,b0,b1,h,et,c,zeta,lam,form,p,rr):
 b0,b1,c,h,zeta,lam,af=map(lambda x:F(str(x)),[b0,b1,c,h,zeta,lam,form[-1]])
 uc,ub,mn,a,x1,x2,y1,y2,b=map(lambda x:F(str(x)),rr)
 assert 13<=n<=34 and zeta==F(2,5) and lam>1
 C=b1+2/b0
 assert ub**2>=n-1+b1*ub and mn*ub<=1 and mn>0 and uc>0;Z=(c-2)/b0
 f=lambda u: 3*u+1/u-C
 assert 0<a<=x1<x2<y1<y2<=b and f(a)>Z and f(b)>Z and a<1/2 and b>1
 assert f(x1)>=mn>=f(x2) and f(y1)<=mn<=f(y2)
 pA,pa,pd,pg,pq,pj,th=[F(z,10**14) for z in p[-11:-4]]
 GA=F('.54716683')*(n+4)/(4*n)*th*lam*af**2
 assert pd<=0 and pj>=0 and pd+GA*b1*ub**2/(2*n)>=0
 z=r; J0=1+z*z-b1*z
 minv=1
 for lo,hi,dt in [(a,x2,0),(x1,y2,mn),(y1,b,0),(a,b,Z)]:
  zD=z*dt if dt else 3*z*z+1-C*z
  Q=((pA-pa*uc)*z+pd*(zD-F('.4')*z))*J0**2+pa*n*z**2*J0-n*(z*(1-zeta*z)-(uc-zeta)/n*J0)**2*z*GA+(pg*z+pq*zD)*(n*z*z-J0)*J0-pj*(n*z**4-zD*J0)*J0
  knots=[lo]+[F(k,100) for k in range(12,300,1) if lo<F(k,100)<hi]+[hi]
  for i,j in zip(knots,knots[1:]):
   G=grid(16,i,j)
   minv=min(minv,F(min(Bv(G,Q)),G[0,0]*Q.n))
 print('price',float(minv),'delta margin',float(pd+GA*b1*ub**2/(2*n)),flush=True)
 assert minv>F('.00000001')

def run(rows,radial=True):
 for row in rows:check(*row)
 if not radial:return
 global uc,ub
 for row in rows:
  uc,ub=map(lambda x:F(str(x)),row[-1][:2])
  verify(*row[:-1])

ROWS=[[13,0.41,0.42,2.08,0.2,2.271,0.4,5.92028518769304,[0.55056940139937,-0.00496761878491,-0.01653371307574,0.23262837670069,-0.09379395960206,0.02441566163105,0.00035622306277,-0.00560887016674,0.00155942977593,-0.00668936597094,0.00458965406855,-0.00104235101604,-0.00054996453931,0.00021135067999,-0.00039649609937,0.00047323299218,-0.00027222736803,0.00009562104265,-0.00001479818209,0.01653371197177,0.24071885913748],[7174226368265,8295998639599,-31080620073777,13857294068418,35140331743981,-26530383452374,-18172669218588,17879664008937,3733216209147,-5688553167118,228333199861,708080416929,-140290666103,200499398735,856833339620,332725715254,-2370841601834,-1500928659347,2806233445799,1121343177380,-1732611401174,-117020180873,453418402768,-71963767203,-25949748608,5953809253,2000000000,0,0,0,0,0,28479168701,37722347726,-127702898519,-49038507358,268465134677,-85843695813,-154813324032,108329425207,-3622146053,-12164694017,2406083533,260804228147,-1787180010193,-1737738210933,4350341416530,-106059745225,1884874031078,128744215637726,27886022376529,0,0,-40852418563529],[3.5,3.69,0.27,0.185,0.201,0.202,1.654,1.655,1.802]],[13,0.42,0.43,2,0.2,2.306,0.4,6.01612677745494,[0.54455625705008,-0.003673520354,-0.01594304342531,0.24117475652987,-0.09067812707481,0.01498839917664,0.00138160510303,-0.00311837628471,0.00085349523468,-0.00634854251687,0.00444560846412,-0.00101483584796,-0.00050067874736,0.00019256756633,-0.00035218329259,0.0004625686719,-0.00030435183858,0.00011604902114,-0.0000182735064,0.01594307252315,0.25248834974393],[6706152301589,7758431423535,-30823872334013,14388342603524,34356662305935,-26569854187929,-17415532328538,17499361110203,3451089380435,-5430577095377,236367915760,659911255030,-130372380126,202192576161,857251067292,324702971238,-2410742854145,-1599661311797,2923878539609,1284470033266,-1851428572023,-216580187726,523039008247,-53606231357,-45301503255,9280619355,2000000000,0,0,0,0,0,12814703955,32880259339,-71162248907,-89161326101,236089908034,-38080592465,-159493989155,92161293254,4333730932,-13210908927,2381524101,291775745119,-1993549263648,-2025549581873,4963010491807,-127758342782,2211901892540,131108318056207,27552139280313,0,0,-41115289067979],[3.5,3.69,0.27,0.186,0.206,0.207,1.614,1.615,1.787]]]
run(ROWS)

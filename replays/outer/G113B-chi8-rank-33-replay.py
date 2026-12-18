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
def Bv(G,A):assert len(A.a)<=97;return G[:,:len(A.a)]@A.a

cstar=F('.79788456080286535587989211986876373695171726233')
from functools import lru_cache
from math import prod
@lru_cache(None)
def intervals(n,y):
 # L and T polynomial recurrences; short alternating Taylor for density at scalar center via half-power or direct
 A=(cstar if n%2 else F(1))/prod(range(n-2,0,-2))
 m=10**121
 if y>=15: # each r>=14.5, use analytic tail bound only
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
r=P([0,1]);t=r*r;J=(r+4)**20;rJ=r**3*J
def field(A):
 x=num(0);dx=num(0);ddx=num(0)
 for i,a in enumerate(A):
  x+=a*4**i*(r-F(9,2))**i*(r+4)**(20-i)
  if i:
   dx+=a*4**(i-1)*34*i*(r-F(9,2))**(i-1)*(r+4)**(19-i)
   if i>1:ddx+=a*4**(i-1)*34*i*(r+4)**(18-i)*((i-1)*(r-F(9,2))**(i-2)*(r+4)-(i+1)*(r-F(9,2))**(i-1))
   else:ddx+=-68*a*(r+4)**17
 return x,dx,ddx
lag=[]
for i in range(9):
 y=num(1)
 for j in range(9):
  if i!=j:y=y*P([-j,1])/(i-j)
 lag.append([sum(F(y.a[j]*binom(k,j),y.n*binom(8,j)) for j in range(k+1)) for k in range(9)])
den=lcm(*(z.denominator for v0 in lag for z in v0))
interp=np.array([[int(z*den) for z in v0] for v0 in lag],dtype=object).T
error=np.minimum(interp,0).sum(axis=1)[:,None]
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
  d=n-1;H0=F('.55163529')-(b-da)*F('.43082928')
  Y0=Y-(b-b0)*k*J
  for K in [F(0),F(1,2*d),F(1)]:
   ell=max((1-2*K)/(d-1),F(1,d));X0=[];X1=[]
   for j in range(9):
    u=h+j*(r-h);H=u-b;G=t-u*u
    M0=lambda y,z:r*((t*(1-b*u)+(t-n)*u*u)*y-r*G*z)
    X0.append(-rJ*u*H0+M0(Y0,Y1)+(r-u)**2*M0(w,w1)+2*(r-u)*G*(r**3*K*H-t)*w+(4-u)*M0(f,f1)+r**3*K*H*G*f-delta*u*rJ*k-rJ/F(10**6))
    pA,pa,pd=p[-11:-8];du=4*(u-uc)**2/(b1*(n-1+(ub+b1)**2))
    X1.append(rJ*(1-pA-pa*(u-uc)-pd*(du-F('.4')))+r**3*(v*(ell*u*(H*H-delta)-H)+t0*J*(G-d*(1-b*u/2))+wt*J*u*G*(2*K*H-b))+u*(t*(d-t+b*u)*v1+G*(r*v2-v1)))
   Qs.append((K,X0,X1))
 return Qs,[f,v]
@lru_cache(None)
def gc(l,h):return grid(96,l,h)
def verify(n,b0,b1,h,et,price,zeta,lam,ang0,p):
 Z=10**24
 B[n]=b0;U[n]=0;R[n]=[17.3,18.5,19.7,20.8,21.9,22.9,23.9,24.9,25.9,26.8,27.7,28.6,29.5,30.3,31.2,32,32.8,33.6,34.4,35.1,35.9,36.6,37.3,38,38.7,39.4,40.1,40.8,41.5,42.1,42.8,43.4,44.1,44.7,45.3,45.9,46.5,47.1,47.7][n-9];assert p[-2]>=0
 Qs,stored=fields(n,b0,b1,h,et,price,zeta,lam,ang0,p)
 theta=F(p[-5],10**14);ax,bx,*poly,c0,alpha=[F(str(x)) for x in ang0]
 zeta=F(str(zeta));lam=F(str(lam));h0=F(str(h));et=F(str(et));price=F(str(price))
 assert len(poly)==29 and theta>=F(1,10)
 C=F(n+4,2*(n+2))*lam/(lam-1)
 mu=F(".35")
 D=(r+4)**10
 def pair(coeff,k,lead=False):
  a=([F(0)] if lead else [])+coeff
  a=list(np.convolve(np.array(a,dtype=object),[F(binom(k,i),(-4)**i) for i in range(k+1)]))
  assert len(a)<=10
  f=sum(z*4**i*(r-F("4.5"))**i*(r+4)**(10-i) for i,z in enumerate(a))
  fp=sum(z*i*34*4**(i-1)*(r-F("4.5"))**(i-1)*(r+4)**(9-i) for i,z in enumerate(a) if i)
  return f,fp
 P0,P0r=pair(poly[0:7],0)
 Y0,Y0r=pair(poly[7:12],0,True)
 Z0,Z0r=pair(poly[12:17],4)
 Pi,Pir=pair(poly[17:21],3)
 Si,Sir=pair(poly[21:25],4)
 Zi,Zir=pair(poly[25:29],6)
 yh=F(p[-1],10**14)
 us=[h0+j*(r-h0) for j in range(9)]
 om0=max(F(0),(F(str(b0))-F('.36251480'))*F('.29'))
 oms=[om0,F('.005124')]
 radial=[]
 bs=list(map(lambda x:F(str(x)),[b0,b1]))
 for q,(K,X0,X1) in enumerate(Qs):
  b=bs[q//3];args=[]
  for i,u in enumerate(us):
   H=u-b;G=t-u*u;dm=r-u;hx=1-r*K*H;cost=u**2*H**2*K*(1-K)
   Zg=Z0+dm*Zi
   div=u*(P0+dm*Pi-D*c0+2*n*(Y0+dm*Si)+r*Zg*((n-1)*u-t*H))+G*(2*r*Zg+t*(Z0r+dm*Zir+hx*Zi))
   pp=r*(P0r+hx*Pi+dm*Pir)
   vel=G*t*(cost*Pi**2/(4*(n+2))+2*n*C*((Y0r+hx*Si+dm*Sir-u*Zg)**2+cost*Si**2)/mu)
   args.append((u*X0[i]-r**3*theta*vel,u*X1[i]-rJ*F(p[-9],10**14),div,pp))
  radial.append(args)
 bad=[];minv=[10**60]*5;RR=R[n]
 for y in range(2,49):
  a=max(F(str(h)),y-F(1,2));b=min(F(str(RR)),y+F(1,2));l0=(a+b)/2
  if b<=a:continue
  g,tail=intervals(n,y)
  G=np.vstack([gc(a,l0),gc(l0,b)])
  T=Bv(G,r*rJ);V=Bv(G,J)
  for j,f in enumerate(stored):minv[j]=min(minv[j],min((Bv(G,f)*Z)//(V*f.n)))
  W=F('.43082928')-tail;f=W-g/n+F('.55163529')*et
  ph=P0+D*(ax*W+bx*g);dph=D*g*(ax+bx*(n-t))
  def build(s):return Bv(G,s)*Z//(T*s.n)
  for q,args in enumerate(radial):
   if q%3==0:
    b=bs[q//3]
    diff=D*(ax*W+bx*g-alpha*(1-zeta*b)*f)
    Fs=[u*diff+t*alpha*zeta*g*D/n for u in us]
    angs=[]
    for omega in oms:
     om=omega*(F('.36251478')+F('1.5')*omega-b+yh)-F(3,8)*(F(".005124")-om0)**2
     angs.append([r**3*u*u*(theta*(2*(ph+(r-u)*Pi)-D*(W-omega))*D*(W-omega)+J*(om-tail*(b-yh))) for u in us])
   base=[A0+g*A1-r**3*theta*(C*(div+Fs[j])**2/(1-mu)+(t-us[j]**2)*(pp+dph)**2/(4*(n+2))) for j,(A0,A1,div,pp) in enumerate(args)]
   vals=np.array([[build(k+l) for k,l in zip(base,extra)] for extra in angs])
   aa=(interp@np.hstack(vals)+error)//den
   for i,poly in enumerate(zip(*aa)):
    m,k=pos(poly,0)
    minv[2]=min(minv[2],m);minv[3]=min(minv[3],-k)
    if m<=0:bad.append((y,q,i,[float(z)/Z for z in poly]))
 print(n,b0,b1,h,[float(x)/Z for x in minv[:3]],-minv[3],bad[:1],flush=True)
 assert not bad and minv[1]>15*10**18 and minv[2]>10**19 and -minv[3]<=12
 return bad
B={};R={};U={}
def pos(v,k):
 m=min(v)
 if m>10**19 or k==12 or v[0]<=0 or v[-1]<=0:return m,k
 l=[v[0]];r=[v[-1]]
 while len(v)>1:
  v=[(x+y)//2 for x,y in zip(v,v[1:])];l.append(v[0]);r.append(v[-1])
 a,i=pos(l,k+1);b,j=pos(r[::-1],k+1);return min(a,b),max(i,j)

def check(n,b0,b1,h,et,c,zeta,lam,form,p,rr):
 b0,b1,c,h,zeta,lam,af=map(lambda x:F(str(x)),[b0,b1,c,h,zeta,lam,form[-1]])
 uc,ub,mn,a,x1,x2,y1,y2,b=map(lambda x:F(str(x)),rr)
 assert 14<=n<=47 and zeta==F(2,5) and lam>1
 C=b1+2/b0
 assert ub**2>=n-1+b1*ub and mn*ub<=1 and mn>0 and uc>0;Z=(c-2)/b0
 f=lambda u: 3*u+1/u-C
 assert 0<a<=x1<x2<y1<y2<=b and f(a)>Z and f(b)>Z and a<1/2 and b>1
 assert f(x1)>=mn>=f(x2) and f(y1)<=mn<=f(y2)
 pA,pa,pd,pg,pq,pj,th=[F(z,10**14) for z in p[-11:-4]]
 GA=F('.55163529')*(n+4)/(4*n)*th*lam*af**2
 assert pd<=0 and pj>=0 and pd+GA*b1*(n-1+(ub+b1)**2)/(4*n)>=0
 z=r; J0=1+z*z-b1*z
 minv=1
 for lo,hi,dt in [(a,x2,0),(x1,y2,mn),(y1,b,0),(a,b,Z)]:
  zD=z*dt if dt else 3*z*z+1-C*z
  Q=((pA-pa*uc)*z+pd*(zD-F('.4')*z))*J0**2+pa*n*z**2*J0-n*(z*(1-zeta*z)-(uc-zeta)/n*J0)**2*z*GA+(pg*z+pq*zD)*(n*z*z-J0)*J0-pj*(n*z**4-zD*J0)*J0
  knots=[lo]+[F(k,100) for k in range(12,300,1) if lo<F(k,100)<hi]+[hi]
  for i,j in zip(knots,knots[1:]):
   G=grid(16,i,j)
   minv=min(minv,F(min(Bv(G,Q)),G[0,0]*Q.n))
 print('price',float(minv),'delta margin',float(pd+GA*b1*(n-1+(ub+b1)**2)/(4*n)),flush=True)
 assert minv>F('.00000001')

def run(rows,radial=True):
 for row in rows:check(*row)
 if not radial:return
 global uc,ub
 for row in rows:
  uc,ub=map(lambda x:F(str(x)),row[-1][:2])
  verify(*row[:-1])

ROWS=[
[33,0.305,0.31,2.63,0.2,2.092,0.4,4.045793801762666,[0.521856253893242,-0.012577743774828535,-0.038851984364802784,0.7955204229896298,0.22929697279567968,-0.8990165663128279,0.6373197030358446,-0.1948454589489182,0.022438709531902808,-0.011988305472435925,0.012641299568806105,-0.009111429675558731,0.003361159071240737,-0.0004630972008423849,-0.0007020337900479511,0.0028802306816464486,-0.004537520820794701,0.0025860643885680505,-0.0004795158227176336,0.05029474768022546,-0.1791425417821038,0.11950631645984248,-0.01968437197148381,-0.00045329398217260373,0.0015778581658853605,-0.0010858673320234412,0.00019500610887973366,0.00001352222405346485,0.00001851581599688456,-0.00016562520530965705,0.00007036048319949812,0.1332762839009781,0.3489433088608573],[-15760604248877,19452769611998,-5727075938153,187659243095382,-171776864576255,-234214468128521,283041519606415,112616740872775,-290000000000000,162870133285565,-38944061918105,3297851375724,47476284656,1475080891967,-11861152927246,20347826215070,3885108845060,22921919764767,-98489371615965,5247662605897,220196214106978,-290000000000000,175354979056254,-57079491401379,9688816772430,-674153356449,1463620338293,-13357257310268,43701184676345,-61809171020129,36870836016804,-6693240406254,-310782156197,1559436237983,-26657445739,-13307144467350,38148648314059,-52469250782025,41240048133224,-19309949673816,5296230847790,-780552728418,47387183345,129460600769,-1737401905997,-1724226088248,6272843972944,-77713976513,1902604846085,138531423550606,24307315311032,0,408746855,100000000000000],[5.6,5.82,0.17,0.148,0.151,0.152,2.193,2.194,2.241]],
[33,0.31,0.315,2.6,0.2,2.126,0.4,4.045793801762666,[0.521856253893242,-0.012577743774828535,-0.038851984364802784,0.7955204229896298,0.22929697279567968,-0.8990165663128279,0.6373197030358446,-0.1948454589489182,0.022438709531902808,-0.011988305472435925,0.012641299568806105,-0.009111429675558731,0.003361159071240737,-0.0004630972008423849,-0.0007020337900479511,0.0028802306816464486,-0.004537520820794701,0.0025860643885680505,-0.0004795158227176336,0.05029474768022546,-0.1791425417821038,0.11950631645984248,-0.01968437197148381,-0.00045329398217260373,0.0015778581658853605,-0.0010858673320234412,0.00019500610887973366,0.00001352222405346485,0.00001851581599688456,-0.00016562520530965705,0.00007036048319949812,0.1332762839009781,0.3489433088608573],[-18980748757752,21503731667418,-13318693104250,183753740475278,-123325826332991,-290000000000000,290000000000000,131488534799629,-290000000000000,147965324377505,-28955437865484,631162277045,309684811760,2854381982709,-18273596009726,21936765974400,27385086769442,-16686453368857,-76527425644726,9498748522786,210438301076170,-287766026481339,177121437842765,-58258290777412,9953863424311,-695401877239,1656016837107,-14562981668296,46087398695367,-63434532195747,37037246641023,-6648518615428,-768185544297,3656092811260,-1732065469133,-19046949177131,54143417666616,-71597984543237,54722437260904,-25234929190775,6882906776242,-1016039004049,62146586614,102281507155,-1429925252922,-1687894919305,5619048758780,-92182861246,1959019038613,133342323522774,23782594990861,0,7441539272,87727989309669],[5.6,5.82,0.17,0.148,0.154,0.155,2.157,2.158,2.243]],
[33,0.315,0.32,2.56,0.2,2.126,0.4,4.045793801762666,[0.521856253893242,-0.012577743774828535,-0.038851984364802784,0.7955204229896298,0.22929697279567968,-0.8990165663128279,0.6373197030358446,-0.1948454589489182,0.022438709531902808,-0.011988305472435925,0.012641299568806105,-0.009111429675558731,0.003361159071240737,-0.0004630972008423849,-0.0007020337900479511,0.0028802306816464486,-0.004537520820794701,0.0025860643885680505,-0.0004795158227176336,0.05029474768022546,-0.1791425417821038,0.11950631645984248,-0.01968437197148381,-0.00045329398217260373,0.0015778581658853605,-0.0010858673320234412,0.00019500610887973366,0.00001352222405346485,0.00001851581599688456,-0.00016562520530965705,0.00007036048319949812,0.1332762839009781,0.3489433088608573],[-21152808430409,21491756816070,-4647543268255,125707044636617,-21056853064520,-290000000000000,119619949962410,290000000000000,-290000000000000,69213077889887,20845111265734,-12226805625697,1547447740860,3416681847012,-18525349845425,2239717067707,101634897343293,-114340470675090,-78888857994984,160400538856184,23320842327021,-174718372194302,138621324925857,-50858988400688,9217304082442,-666205749011,1618006131754,-14554418690194,47043710408316,-65972977068315,39127557295319,-7082711915377,-878478522259,3576861548989,3914580710682,-45142656966332,111357525839424,-143544681087962,109779912006853,-51154141292012,14178377051320,-2137553675886,134306746397,66299720467,-1182238340306,-1722651176132,5237877325454,-100490567104,2090562877357,133843700381207,23094609721758,0,10514815463,80672614861506],[5.6,5.82,0.17,0.151,0.157,0.158,2.122,2.123,2.206]]
]
run(ROWS)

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
  d=n-1;H0=F('.55163529')-(b-da)*F('.43082928')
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
 B[n]=b0;U[n]=0;R[n]=[17.3,18.5,19.7,20.8,21.9,22.9,23.9,24.9,25.9,26.8,27.7,28.6,29.5,30.3,31.2,32,32.8,33.6,34.4,35.1,35.9,36.6,37.3,38,38.7,39.4,40.1,40.8,41.5,42.1,42.8,43.4,44.1,44.7,45.3,45.9,46.5,47.1,47.7][n-9];assert p[-2]==0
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
 for y in range(2,49):
  a=max(F(str(h)),y-F(1,2));b=min(F(str(RR)),y+F(1,2));l0=(a+b)/2
  if b<=a:continue
  g,tail=intervals(n,y)
  G=np.vstack([gc(a,l0),gc(l0,b)]) if y>0 else gc(a,b)
  T=Bv(G,rJ);V=Bv(G,J)
  for j,f in enumerate(stored):minv[j]=min(minv[j],min((Bv(G,f)*Z)//(V*f.n)))
  W=F('.43082928')-tail;f=W-g/n+F('.55163529')*et
  ph=Vx+D*(ax*W+bx*g);dph=Vp+Dr*g*(ax+bx*(n-t))
  grad=dph**2/(4*(n+2));bt=alpha*zeta*g/n
  def build(s):return Bv(G,s)*Z//(T*s.n)
  for q,(X0,X1,X2) in enumerate(Qs):
   if q%3==0:
    angs=[];B0=F(str(b0 if q==0 else b1))
    diff=ph-D*(c0+alpha*(1-zeta*B0)*f)+2*n*Yx+B0*r*t*Py
    Rw=Rv+bt*D
    om0=max(F(0),(F(str(b0))-F('.36251480'))*F('.29'))
    penalty=[]
    for u,jj in zip(us,J3):
     ua=diff+Ru*u
     hq=((u*ua**2+2*t*ua*Rw+t*Rw**2*(u+jj))/(1-mu)+2*n*t*((t-u*u)*(u*Py**2-2*Py*Yp)+jj*Yp**2)/mu)
     penalty.append(r**3*theta*((r+4)**2*C*hq+grad*jj))
    costs=trans(penalty)
    for omega in [om0,F('.005124')]:
     Q=(2*ph-D*(W-omega))*D*(W-omega)*(r+4)**2+J*omega*(F('.36251478')+F('1.5')*omega-B0+yh)/theta-J*F(3,8)*(F(".005124")-om0)**2/theta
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
 assert 14<=n<=47 and zeta==F(2,5) and lam>1
 C=b1+2/b0
 assert ub**2>=n-1+b1*ub and mn*ub<=1 and mn>0 and uc>0;Z=(c-2)/b0
 f=lambda u: 3*u+1/u-C
 assert 0<a<=x1<x2<y1<y2<=b and f(a)>Z and f(b)>Z and a<1/2 and b>1
 assert f(x1)>=mn>=f(x2) and f(y1)<=mn<=f(y2)
 pA,pa,pd,pg,pq,pj,th=[F(z,10**14) for z in p[-11:-4]]
 GA=F('.55163529')*(n+4)/(4*n)*th*lam*af**2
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

ROWS=[
[44,0.28981,0.29815,2.7,0.2,2.052,0.4,3.962634597516589,[0.5858072567718112,0.003984170907180715,-0.18429446292513832,0.42051213741452353,-0.0885390005939763,0.16562826506195077,-0.08415941134702316,0.0013310560903510068,0.0032023143546774198,-0.004091787981278201,-0.0006500661323873728,0.002465888654096803,-0.001223381344730894,0.00018690733605038196,-0.00004514280440591694,0.00020818001090890922,-0.0002654534195492863,0.00011482455062571494,-0.000015842788210077026,-0.0016789661603064663,0.40458639258552503],[-2013753269268,6611743186470,-158175451863515,290000000000000,135527700735146,-233969742402774,-290000000000000,290000000000000,164239682625297,-290000000000000,138273480452685,-29141429025952,2342077824055,2670936634467,-9817366082167,36421747439957,-156034554718786,270399938566443,-56585846841785,-290000000000000,290000000000000,-66497459295054,-42603350953654,30112683255322,-7008994120155,585708013040,14945736492581,-85390133985688,181332667107086,-175845540685313,76475536176852,-11372127882598,-736381329080,2779050441752,8065027055797,-46214797346761,70779841310471,-42954667321008,2095516149098,10681589494825,-5640826218893,1203849100135,-96550671061,-67067132020,-1713101921620,-2082680261671,7816352406923,-126315302625,2502637735482,139906678191318,19014052291510,168549882168,0,98795555162575],[6.5,6.71,0.14,0.143,0.144,0.145,2.301,2.302,2.316]],
[45,0.28919,0.29489,2.7,0.2,2.047,0.4,3.962634597516589,[0.5858072567718112,0.003984170907180715,-0.18429446292513832,0.42051213741452353,-0.0885390005939763,0.16562826506195077,-0.08415941134702316,0.0013310560903510068,0.0032023143546774198,-0.004091787981278201,-0.0006500661323873728,0.002465888654096803,-0.001223381344730894,0.00018690733605038196,-0.00004514280440591694,0.00020818001090890922,-0.0002654534195492863,0.00011482455062571494,-0.000015842788210077026,-0.0016789661603064663,0.40458639258552503],[-8532525993400,30184668006004,-195475506397998,290000000000000,207195190913485,-290000000000000,-290000000000000,290000000000000,173279810668886,-290000000000000,134247578722915,-27497291164389,2144981029074,14807241495759,-47043595442699,55872066277735,-118204366155777,219646180508431,-37325273210653,-290000000000000,290000000000000,-68839305968828,-40522539664260,29193225480577,-6797413964583,566063116408,25872658724605,-142131389325898,290000000000000,-270227089963911,113276835205792,-16413196760211,-4082435566459,19441880485326,-25790782789426,-15088027655565,72289634197193,-76147177863713,37545122321430,-8372013835030,161648097314,250273103295,-30713644383,-146227809894,-1056596646225,-1608008020840,5397161582151,90798756,1608013211629,109282144374128,17370378717129,197766840686,0,100000000000000],[6.6,6.79,0.14,0.144,0.144,0.145,2.305,2.306,2.314]],
[46,0.2886,0.29173,2.7,0.2,2.044,0.4,3.962634597516589,[0.5858072567718112,0.003984170907180715,-0.18429446292513832,0.42051213741452353,-0.0885390005939763,0.16562826506195077,-0.08415941134702316,0.0013310560903510068,0.0032023143546774198,-0.004091787981278201,-0.0006500661323873728,0.002465888654096803,-0.001223381344730894,0.00018690733605038196,-0.00004514280440591694,0.00020818001090890922,-0.0002654534195492863,0.00011482455062571494,-0.000015842788210077026,-0.0016789661603064663,0.40458639258552503],[-20384935868715,58499879966644,-218917683942043,290000000000000,239251371560756,-290000000000000,-290000000000000,289888065390428,91115872805391,-169294489729680,64562954049861,-9061785074019,281965943012,30170389520266,-47202730245630,-74736060051106,33797675629179,290000000000000,-176889167640627,-290000000000000,290000000000000,32245859074905,-144421400171309,73443890400659,-15691900609442,1261732067029,34811507753656,-171081521467709,290000000000000,-184239888964021,15949761428634,15352458931990,-8259805460748,27407301218134,3018884673516,-142460778291648,290000000000000,-289141154457536,168044941437239,-59309164343795,12488813199072,-1443101277822,70929495333,-215572196189,583359096991,-487427238941,2905618589088,-19181433046288,0,33593742620658,13381609343125,284581922855,0,100000000000000],[6.6,6.86,0.14,0.144,0.144,0.145,2.309,2.31,2.315]],
[47,0.28802,0.28868,2.78,0.2,2.042,0.4,3.962634597516589,[0.5858072567718112,0.003984170907180715,-0.18429446292513832,0.42051213741452353,-0.0885390005939763,0.16562826506195077,-0.08415941134702316,0.0013310560903510068,0.0032023143546774198,-0.004091787981278201,-0.0006500661323873728,0.002465888654096803,-0.001223381344730894,0.00018690733605038196,-0.00004514280440591694,0.00020818001090890922,-0.0002654534195492863,0.00011482455062571494,-0.000015842788210077026,-0.0016789661603064663,0.40458639258552503],[-27757021295630,85259806725479,-264656502419933,290000000000000,290000000000000,-290000000000000,-290000000000000,182518478473030,241904679967026,-257066467980196,88532383769354,-11551544907877,271116424753,34114795846754,-42829214624073,-113537654386230,89084664456812,244575655240644,-151973717284987,-290000000000000,290000000000000,19113596076725,-131911154918823,68627093118565,-14831347537952,1202113098403,42139224703575,-192142134228040,290000000000000,-136718210125310,-30039850050665,27949882573658,-9632702838699,35858610237145,-23251339474370,-99107153910545,257976279308019,-290000000000000,186257982080436,-72493876754362,16921700065751,-2190635868624,122305773732,-50505243166,107308241521,-143160503907,11667668449972,-79427255082906,0,10000000000000,14179670727692,611370172262,0,100000000000000],[6.7,6.93,0.14,0.143,0.144,0.145,2.313,2.314,2.316]]
]
run(ROWS)

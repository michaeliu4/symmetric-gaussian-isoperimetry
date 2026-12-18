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
 if y>=13: # each r>=12.5, use analytic tail bound only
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
def fields(n,b0,b1,h,et,price,lam,ang0,p):
 et,price=F(str(et)),F(str(price))
 b0,b1,h=map(lambda z:F(str(z)),[b0,b1,h]);p=[F(x,10**14) for x in p]
 M=13;assert len(p)==48;w,w1,_=field(p[32:43]);theta=p[-5]
 assert theta>=0 and theta<=4
 Y,Y1,_=field(p[:M]);f,f1,_=field(p[M:2*M]);v,v1,v2=field(p[2*M:2*M+6]);k,t0,wt,da=p[-4:]
 assert k>=0 and t0>=0 and wt>=0
 delta=(b1-b0)**2/4
 Qs=[]
 for b in [b0,b1]:
  assert 0<=b-da<=F('.52131')
  d=n-1;H0=F('.537976')-(b-da)*F('.39941512')
  Y0=Y-(b-b0)*k*J
  for K in [F(0),F(1,2*d),F(1)]:
   ell=max((1-2*K)/(d-1),F(1,d));X0=[];X1=[]
   for j in range(5):
    u=h+j*(r-h);H=u-b;G=t-u*u
    M0=lambda y,z:r*((t*(1-b*u)+(t-n)*u*u)*y-r*G*z)
    X0.append(-rJ*u*H0+M0(Y0,Y1)+(r-u)**2*M0(w,w1)+2*(r-u)*G*(r**3*K*H-t)*w+(4-u)*M0(f,f1)+r**3*K*H*G*f-delta*u*rJ*k-rJ/F(10**6))
    X1.append(rJ+r**3*(v*(ell*u*(H*H-delta)-H)+t0*J*(G-d*(1-b*u/2))+wt*J*(F(str(U[n]))*b/F(str(B[n]))-u))+u*(t*(d-t+b*u)*v1+G*(r*v2-v1)))
   Qs.append((trans(X0),trans(X1),trans([-rJ*(b-da)*(h+i*(r-h)) for i in range(5)])))
 return Qs,[f,v]
@lru_cache(None)
def gc(l,h):return grid(96,l,h)
def verify(n,b0,b1,h,et,price,lam,ang0,p):
 Z=10**24
 B[n]=b0;U[n]=0;R[n]=[14.3,15.1,15.9,16.7,17.5,18.2][n-10];assert p[-2]==0
 Qs,stored=fields(n,b0,b1,h,et,price,lam,ang0,p)
 theta=F(p[-5],10**14);ax,bx,*poly,alpha=[F(str(x)) for x in ang0]
 lam=F(str(lam));h0=F(str(h));et=F(str(et));price=F(str(price))
 C=F(n+4,2*(n+2))*lam/(lam-1)
 A=F('.537976')*(n+4)*price*lam*alpha**2/(4*n)
 D=(r+4)**6;Dr=D*(r+4)
 Vx=sum(c*4**j*(r-F('4.5'))**j*(r+4)**(6-j) for j,c in enumerate(poly))
 Vp=sum(c*j*34*4**(j-1)*(r-F('4.5'))**(j-1)*(r+4)**(6-j) for j,c in enumerate(poly) if j)*r
 us=[h0+j*(r-h0) for j in range(5)];z=F('3.4')
 J3=[(r-u)*(1+r*(u*u-(h0+2*z)*u+2*h0*z+z*z)/(h0*z*z)) for u in us]
 Au,Aj,Ai=[trans([r**3*theta*x for x in G0]) for G0 in [us,J3,[num(1)]*5]]
 bad=[];minv=[10**60]*5;RR=R[n]
 for y in range(2,24):
  a=max(F(str(h)),y-F(1,2));b=min(F(str(RR)),y+F(1,2));l0=(a+b)/2
  if b<=a:continue
  g,tail=intervals(n,y)
  G=np.vstack([gc(a,l0),gc(l0,b)]) if y>0 else gc(a,b)
  T=Bv(G,rJ);V=Bv(G,J)
  for j,f in enumerate(stored):minv[j]=min(minv[j],min((Bv(G,f)*Z)//(V*f.n)))
  W=F('.39941512')-tail;f=W-g/n+F('.537976')*et
  ph=Vx+D*(ax*W+bx*g);dph=Vp+Dr*g*(ax+bx*(n-t))
  sq=C*(r+4)**2*(ph-alpha*D*f)**2;grad=dph**2/(4*(n+2))
  angs=[]
  for omega in [F(0),F('.01706')]:
   Q=(2*ph-D*(W-omega))*D*(W-omega)*(r+4)**2-sq
   angs.append([Bv(G,A0*Q-A1*grad-A2*J*g*A)*Z//(T*(A0*Q-A1*grad-A2*J*g*A).n) for A0,A1,A2 in zip(Au,Aj,Ai)])
  for q,(X0,X1,X2) in enumerate(Qs):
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
 assert minv[1]>15*10**18 and minv[2]>10**19 and -minv[3]<=7
 print(n,b0,b1,h,[float(x)/Z for x in minv[:3]],-minv[3],bad[:1],flush=True)
 return bad

B={};R={};U={}
def pos(v,k):
 m=min(v)
 if m>12*10**19 or k==12 or v[0]<=0 or v[-1]<=0:return m,k
 l=[v[0]];r=[v[-1]]
 while len(v)>1:
  v=[(x+y)//2 for x,y in zip(v,v[1:])];l.append(v[0]);r.append(v[-1])
 a,i=pos(l,k+1);b,j=pos(r[::-1],k+1);return min(a,b),max(i,j)

ROWS=[
[13,0.47,0.49,2.08,0.2575,0.11,7.11731848,[0.56960007,0.01719399,0.0738017,0.23825729,-0.07974987,-0.00731159,0.0049639,0.00244269,-0.00085901,0.15008827],[10935713071366,11695244796668,-43103872413032,23512736156249,30388130591048,-39893021854835,-954914511321,20142885479836,-6252949793967,-3198551848674,1919340633378,-199580825900,-22046937982,1115437019625,2255238799939,-4849612858183,-6559415099164,11890708864873,5622338265934,-14291900337946,78446039582,7021427304469,-1839896322774,-1120942494866,578114495510,-70994059553,195811260180,721409973034,-676193658023,-3018416009460,1501355102397,1872904537227,133788317231,369999253322,295959581108,-789348211628,-614607558902,1642625679029,-324673799531,-1039900713585,861688549390,-263693742058,29164454881,97111541286346,21800722753586,0,0,-3131000000000]],
[13,0.455,0.47,2.24,0.2525,0.128,9.4702489,[0.49724206,-0.00028911,0.12084615,0.23557998,-0.13885015,0.05082488,0.01260294,-0.02012834,0.00480235,0.10911138],[12133590704167,11223833096308,-42218018352722,16609443429532,36495356606513,-26672542579892,-17665112407359,12082503475969,9256033640053,-4696059020945,-3166935938021,2276395502655,-373076494968,1228750371194,2223899404115,-5330049576105,-5787967314798,9809550182229,2180093256471,-7657789783003,3376316840434,-46666622254,-1382188002824,1483119482947,-624381932646,90927670407,111699801246,284731278415,-752397325352,-1571018465895,1610075605374,1565013146671,250235056927,218395222023,522217180372,-433018656118,-1632127821184,2001973974073,333345995698,-1766214279260,1171768878886,-328095142648,34740960353,93008556596032,17584799427139,0,0,1607126258195]],
[12,0.52,0.5548,1.81,0.2825,0.071,4.99601914,[0.56964792,0.03267816,0.07656555,0.26606021,-0.06557012,-0.05608297,0.01513033,0.0135652,-0.00454522,0.21010628],[12592569184401,5091182776769,-34901199937123,33816303893145,8212306525536,-37887423445442,11150676296874,14066913432535,-6697309281929,-1523027166159,1178418017520,-123217102341,-9175219560,1515671587457,2024096679083,-7011374894838,-6069237618864,11924264552075,2496115107116,-10351783322796,1810667686851,3769697839843,-1374262944528,-430538480753,257132114772,-28149322308,196616512056,445363734648,-1433280375167,-2424638471503,3182291615873,2170676887337,198592386064,410459357358,140263933079,-495327346571,-145322158719,872699668690,-528602031746,-330636650018,464588687530,-170729005592,20895258729,75100971689483,20093591258419,0,0,3349000000000]],
[12,0.5,0.52,1.83,0.2715,0.096,5.80391718,[0.55273128,0.02487125,0.08719725,0.24425404,-0.07443567,-0.0280219,0.01024826,0.00673664,-0.00236825,0.18459177],[11838546804700,5599637501373,-34330007869844,32968497570538,10747426422933,-38332463428060,7760854699506,15450878305511,-5151088913248,-2475170515228,1048317810771,57236187403,-40271769765,1527458288054,2088622135619,-6981124298455,-6462131742462,11587156767501,3164718240047,-9733051603591,1190859677808,3388112386873,-1012958754555,-404929526571,189022946631,-15316881660,207200576235,512209026940,-1306872675986,-2518411044286,2699620237784,1976001508269,129179005796,401214359619,318005595185,-675062482712,-316173350630,1224636013345,-605818456544,-486280864425,587580610179,-206179518803,24619144491,85766142462763,21216807472534,0,0,-131000000000]],
[12,0.49,0.5,2,0.2685,0.105,7.26151071,[0.52501303,0.01887857,0.10363805,0.2376364,-0.09712517,-0.00303596,0.01056575,-0.00007039,-0.00065964,0.14615608],[11327478869050,5915230834157,-33164840144829,29942455568469,8873764253156,-39629223084868,13254982085771,18028996138896,-9887284250298,-2490741811965,2132205657574,-153748937780,-52507294007,1556362569114,2212919576104,-7213173209486,-7969095165787,11484612508739,6184354266586,-10751670416281,-400787957171,4798457218174,-1249096025350,-686095019966,361916628130,-44579036552,267961022445,688827096694,-1171295787918,-2643125844098,1845344187649,1737141063648,93673605235,305918531091,607987270063,-245330740941,-817743667992,571883481835,65214815263,-331372802186,256470601711,-89382575282,11677966127,96222051455090,21249009816404,0,0,-2131000000000]]
]
for row in ROWS: assert not verify(*row)


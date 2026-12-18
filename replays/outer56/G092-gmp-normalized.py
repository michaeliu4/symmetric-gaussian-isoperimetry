import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'vendor'))
from gmpy2 import mpq as F, mpz, gcd as gmp_gcd
from math import factorial as fac,comb as binom,gcd,lcm
import numpy as np
def num(x):return x if isinstance(x,P) else P([F(x).numerator],F(x).denominator)
class P:
 def __init__(self,a,n=1):
  a=list(map(mpz,a));n=mpz(n);g=gmp_gcd(n,*a);self.a=np.array([v//g for v in a],dtype=object);self.n=n//g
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
def Bv(G,A):assert len(A.a)<=65;return G[:,:len(A.a)]@A.a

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
def fields(n,b0,b1,h,p):
 b0,b1,h=map(lambda z:F(str(z)),[b0,b1,h]);p=[F(x,10**14) for x in p]
 M=13;assert len(p)==47;w,w1,_=field(p[32:43])
 Y,Y1,_=field(p[:M]);f,f1,_=field(p[M:2*M]);v,v1,v2=field(p[2*M:2*M+6]);k,t0,wt,da=p[-4:]
 assert k>=0 and t0>=0 and wt>=0
 Qs=[];delta=(b1-b0)**2/4
 for b in [b0,b1]:
  assert 0<=b-da<=F('.46360')
  d=n-1;H0=F('.54352304')-(b-da)*F('.41091051')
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
def gc(l,h):return grid(64,l,h)
def verify(n,b0,b1,h,p):
 Z=10**24
 B[n]=b0;R[n]=AP[n-23];U[n]=0;assert p[-2]==0
 Qs,stored=fields(n,b0,b1,h,p)
 bad=[];minv=[10**60]*5;RR=R[n]
 for y in range(2,30):
  a=max(F(str(h)),y-F(1,2));b=min(F(str(RR)),y+F(1,2));l0=(a+b)/2
  if b<=a:continue
  g,tail=intervals(n,y)
  G=np.vstack([gc(a,l0),gc(l0,b)]) if y>0 else gc(a,b)
  T=Bv(G,rJ);V=Bv(G,J)
  for j,f in enumerate(stored):minv[j]=min(minv[j],min((Bv(G,f)*Z)//(V*f.n)))
  for q,(X0,X1,X2) in enumerate(Qs):
   aa=[]
   for p0,p1,p2 in zip(X0,X1,X2):
    P0=p0+g*p1+tail*p2
    aa.append((Bv(G,P0)*Z)//(T*P0.n))
   for i,poly in enumerate(zip(*aa)):
    v12=[12*x//binom(4,j) for j,x in enumerate(poly)]
    m,k=pos(v12,0)
    minv[2]=min(minv[2],m//12);minv[3]=min(minv[3],-k)
    if m<=0:bad.append((y,q,i,[float(z)/Z for z in poly]))
 assert minv[1]>15*10**18 and minv[2]>10**19 and -minv[3]<=8
 print(n,b0,b1,h,[float(x)/Z for x in minv[:3]],-minv[3],bad[:1],flush=True)
 return bad

B={};R={};U={}
AP=[25.7,26.3,27,27.6,28.2,28.8]
def pos(v,k):
 m=min(v)
 if m>12*10**19 or k==12 or v[0]<=0 or v[-1]<=0:return m,k
 l=[v[0]];r=[v[-1]]
 while len(v)>1:
  v=[(x+y)//2 for x,y in zip(v,v[1:])];l.append(v[0]);r.append(v[-1])
 a,i=pos(l,k+1);b,j=pos(r[::-1],k+1);return min(a,b),max(i,j)


ROWS=[
[23,0.37628,0.4083,2.4,[-8770939411001,87322530309939,36590633802047,-228775128262072,18200745979137,266201521349104,-154232101530754,-92843568008985,143091602305504,-70545146135171,18122836880914,-2594474917558,177364232549,1035628324,-2744399956340,16991255572924,24221563855860,-109174840637377,17713427520585,155666476613345,-106518906550437,-59638367660348,101426709961811,-49183018858488,10740792726510,-903942882922,263414658039,-3097038665466,11737893722561,-13453930932822,-4307976336982,10829970453677,1932582608,1026440199776,-1003089028937,1488083775683,8229487868776,-26552341625258,31739883605755,-19866706318933,6929037155601,-1275610001952,96663588719,14244830933982,215573398905,0,24310175714193]],
[24,0.37465,0.4,2.48,[-10085192162270,84100761179017,65576621493140,-216700873794928,-30399138295322,290000000000000,-178162468547006,24924844780492,-43594776005919,71624754526602,-40609513339269,10131593486729,-956699187708,15470960015,-1218248843825,15841102471343,33213082815566,-89546261243229,-31284391033751,204047455741231,-177057358734804,36241806372314,28791097106559,-19775551099086,4685493279460,-403594231550,335555238406,-3735635433247,13496782132687,-15150608055950,-3850974261418,10696563695390,0,0,0,0,0,0,0,0,0,0,0,13850360726836,267954323051,0,31440251398619]],
[25,0.37312,0.3923,2.48,[-13086104088013,80274736159171,93380197313039,-205757945194869,-100698510428314,290000000000000,-107188915934642,65842271573155,-213341651869942,217937879620715,-99926069037704,22004383206588,-1902884050262,75066436286,-2280204025146,13161230950230,42165245691507,-85293909374243,-47659078394291,218254496590282,-219305329146165,113250966858975,-34974608444635,6963185264580,-909519456688,62233811482,541011830479,-5318494200700,17243099163959,-18230633263264,-2787163509317,9862757309657,0,0,0,0,0,0,0,0,0,0,0,13822252164918,284269420357,0,35100257330937]],
[26,0.37167,0.385,2.58,[-15959570017743,67214329952060,129505713795381,-149878433434438,-271387988131016,290000000000000,213071610700170,-290000000000000,-71010013816783,223371389367788,-122868587156236,29012820530132,-2600672214222,125431352494,-2334942714486,6514028712732,43183589562287,-34715195810285,-104134768594064,136893815576601,-1428113863870,-85440394370108,61025940164728,-19221057571141,2900897932082,-167973955706,779654129075,-6439085318189,17060227004280,-11962923987623,-10724840181042,12209880028808,0,0,0,0,0,0,0,0,0,0,0,12902786877120,273280808032,0,35546535571734]],
[27,0.37031,0.378,2.66,[-19439019678306,62230429700021,148972528558650,-139286614600729,-290000000000000,290000000000000,125413492230570,-98706558558488,-231355192348186,290000000000000,-136636746154456,30130750647039,-2596510394230,395358795448,-4205446924992,1797201138624,66340601272287,-43386661488683,-176482438034105,273692439928785,-94022291661163,-78905798395803,86304517732143,-33735814423346,6219889235581,-451769748379,1237962712712,-9675225884457,25453375616320,-22605133519031,-3176418056045,9459001291226,0,0,0,0,0,0,0,0,0,0,0,13024157401442,271083979381,0,37031000000000]],
[28,0.36901,0.3714,2.66,[-23289639550716,57166995007459,162898534425934,-121706783223402,-290000000000000,231255668601942,134038569369539,-27084452174560,-282615868702295,290000000000000,-125316023257602,26053221929305,-2142965969597,891496983805,-6798191144193,-1981842920760,83080005247808,-49242815216623,-195998233059290,290000000000000,-81161858316033,-108082334466828,107593680894658,-41730463072304,7768248625362,-574131945676,1780535455238,-13677020348307,36418580874779,-36946394736873,6682587676588,6210313728349,0,0,0,0,0,0,0,0,0,0,0,17257641513706,314271180716,0,36901000000000]]
]
for row in ROWS: assert not verify(*row)


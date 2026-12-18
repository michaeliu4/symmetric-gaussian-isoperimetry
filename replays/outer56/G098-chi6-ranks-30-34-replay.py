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
  assert 0<=b-da<=F('.42130')
  d=n-1;H0=F('.54716683')-(b-da)*F('.41928127')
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
 B[n]=b0;R[n]=AP[n-7];U[n]=0;assert p[-2]==0
 Qs,stored=fields(n,b0,b1,h,p)
 bad=[];minv=[10**60]*5;RR=R[n]
 for y in range(2,42):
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
 assert minv[1]>15*10**18 and minv[2]>10**19 and -minv[3]<=11
 print(n,b0,b1,h,[float(x)/Z for x in minv[:3]],-minv[3],bad[:1],flush=True)
 return bad

B={};R={};U={}
AP=[13.3,14.5,15.6,16.7,17.7,18.7,19.6,20.6,21.4,22.3,23.1,23.9,24.7,25.5,26.3,27,27.7,28.4,29.1,29.8,30.5,31.1,31.8,32.4,33.1,33.7,34.3,34.9]
def pos(v,k):
 m=min(v)
 if m>12*10**19 or k==12 or v[0]<=0 or v[-1]<=0:return m,k
 l=[v[0]];r=[v[-1]]
 while len(v)>1:
  v=[(x+y)//2 for x,y in zip(v,v[1:])];l.append(v[0]);r.append(v[-1])
 a,i=pos(l,k+1);b,j=pos(r[::-1],k+1);return min(a,b),max(i,j)



ROWS=[
[30,0.3394,0.3593,2.58,[-25653244713167,29597529241776,173560117111673,-26660002236898,-290000000000000,-18923673462327,290000000000000,27400071089753,-290000000000000,201411788724089,-58610505308571,7198849024510,-226490367209,2804861946609,-10673815142696,-33661268925834,163149775277891,-87900405701376,-253801956955015,290000000000000,73121707956123,-290000000000000,204314366023260,-68796028742821,11598258303268,-785996305477,2315100145278,-16338826535311,38052044095305,-26722711584198,-12260112104497,15591239692882,-608479728199,2991195181315,1623989024635,-32260654060588,91326777474268,-124061331073255,94960356437590,-43091245085907,11472097797894,-1648235626344,97991057398,16113158053118,213855406817,0,33940000000000]],
[31,0.3383,0.3536,2.58,[-27362929476870,24383446262449,154597031075056,43113796896265,-290000000000000,-108526825874334,290000000000000,110938299297061,-290000000000000,124592589842528,-4614712287547,-7597306408550,1244908988408,4834326044215,-20088943387923,-23769909561380,167598582059731,-95622775497040,-255244362573408,290000000000000,78655983992873,-290000000000000,198110203223401,-64204479861000,10294200090454,-653014362979,2885443679348,-20077006706482,46449341048771,-34106864540770,-10117277744240,15449530886388,-1117262683874,6377694857019,-6318612785578,-30804842408325,117384416841303,-176294906473263,143319631653617,-67866830912737,18630652867498,-2734217709949,164775746111,15685749261372,243351599092,0,33830000000000]],
[32,0.3372,0.3482,2.66,[-27488466136187,19751816069690,106923778054854,164327732146144,-290000000000000,-249616244763418,284518304813922,251042961694865,-290000000000000,-5714867988753,88459033928842,-33594072499768,3884864836142,7371576123016,-33731928424222,2986660353543,141239001054499,-84062720385146,-254168638065556,290000000000000,77721241862420,-290000000000000,196378014081504,-62161734760787,9533704845305,-559853345645,3173901194590,-21241482133105,46652794242425,-30298796585189,-14407625477836,16464780680993,-1875068530454,11755715217226,-20088661420311,-23301309059527,149187748570654,-249952488330298,215049125636000,-105736142057974,29818531118973,-4461653124428,272429914881,15359308342746,255808558566,0,33720000000000]],
[33,0.3363,0.343,2.66,[-27733047488726,7021401774311,105675187024752,205891456056266,-290000000000000,-290000000000000,271442297492165,290000000000000,-290000000000000,-26674394956289,100101253309690,-36109781319087,4080020259385,7224471195586,-27231569052291,-15258082996407,124913219407553,-2159823118193,-281382919050640,187923461924955,176313791381512,-290000000000000,155640239476422,-39360221150228,4338890388861,-117632612834,4053431214184,-26191821752254,55790735406340,-36197409983085,-13644491629127,16380022228034,-1784223251737,10244271176335,-14431062908688,-31621366265851,149484447658362,-235715901312196,195886751906483,-93570050611402,25621544307919,-3705182719318,216612614877,15149272021408,296513536844,0,33630000000000]],
[34,0.3353,0.3381,2.74,[-26407742588291,-2701371380789,77916069167985,273787199177108,-290000000000000,-290000000000000,180335289404244,290000000000000,-97054161843882,-241061530476608,204092267535408,-60473516671910,6326866124213,7249804377406,-25189820759508,-7528304696010,53838561866004,116868817967152,-290000000000000,49258318921612,290000000000000,-290000000000000,113122633226681,-15739664569942,-1094730088845,355322740490,4420037568748,-27487687934386,55583531900819,-31510506962014,-18323365748886,17431633731883,-1842516393597,10571275609632,-17794882105780,-16787595494877,117025664138258,-195588945143512,165705715942493,-79278241040689,21403393483389,-2990306656200,163417803653,14818777083840,314865851291,0,33530000000000]]
]
for row in ROWS:assert not verify(*row)

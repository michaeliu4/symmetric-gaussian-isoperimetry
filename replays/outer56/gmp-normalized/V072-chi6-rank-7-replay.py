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
R=F('2.6632324746840749427116409423039301655560370342176264')
beta=R-6/R
cf=F('.797884560802865355879892119868763736951717262329869315331851659341315851798603677')/15
anchor=F('.58071873746108973283480478878884465166089955353106107282690340141607273')
@lru_cache(None)
def gf(y):
 series=[(-y*y/2)**i/F(fac(i)) for i in range(560 if y>=4 else 140)]
 pack=lambda x:F(round(10**75*x),10**75)
 return pack(cf*sum(series)),pack(cf*y**7*sum(z/(7+2*i) for i,z in enumerate(series))-anchor) if y!=R else F(0)
gr=gf(R)[0];p=R**6*gr;dstar=F('.42130842')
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
 f=r**6*pp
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
 (b0,h,b1,om0),a,c=row
 b0,h,b1,om0=[F(str(x)) for x in (b0,h,b1,om0)]
 knot=not b0
 if not b0:b0=beta
 n=7;d=6;mu=F('.7');ze=F('.70');price=F('.053')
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
 angprice=lam*alpha**2*F('.547167')*F(11,28)*price
 angpen=F(11,18)*lam/(lam-1)
 us=[r-j*(r-h) for j in range(9)]
 pts=[]
 if knot:
  pts=[(h,F(9,4),F(2)),(R,F(9,4),R),(R,F(3),R),(F(3),F(7,2),F(3))]
 else:pts=[(h,F(5,2),F(2)),(F(5,2),F(7,2),F(3))]
 for y in range(4,14):pts.append((F(y)-F(1,2),min(F(y)+F(1,2),F('13.3')),F(y)))
 bad=[];depth=0;rd=0;vm=0;count=0
 # precompute radial, phase, K-dependent drift pieces
 common=[]
 for j,u in enumerate(us):
  diff=r-u
  common.append((phi+diff*Pi,dp+diff*Pi1+Pi, Ps+diff*Si,Ps1+diff*Si1+Si,Py+diff*Zi,Py1+diff*Zi1+Zi))
 Rs=[]
 for b in (b0,b1):
  KK=[]
  for K,el in [(0,F(1,5)),(F(1,24),F(11,60)),(F(1,8),F(1,6)),(1,F(1,6))]:
   aa=[]
   for j,u in enumerate(us):
    H=u-b;g=t-u**2;A=t*(1-b*u)+(t-n)*u**2
    M=lambda f,df:A*f-r*g*df
    T=(r-R)**2+r-u if knot else num(1)
    PH,PHr,PS,PSr,PY,PYr=common[j]
    grad=lambda p0,p1:t*g*((p0-r*K*H*p1)**2+u**2*H**2*K*(1-K)*p1**2)
    angvel=grad(PHr,Pi)/36+angpen*2*n*grad(PSr-u*PY,Si)/mu
    div=u*(PH+2*n*PS-E*R**3*(b-beta)*a[16]+r*(d*u-t*H)*PY)+g*(2*r*PY+t*PYr-r*t*K*H*Zi)
    A0=u*(M(Y,Y1)+(r-u)*M(eta,e1)+(r-u)**2*M(w,w1d)+g*(t*K*H-r)*(eta+2*(r-u)*w)-F0*T/F(10**6))-theta*t*angvel
    A1=u*(t*v*(el*u*(H**2-delta)-H)-r*v1*K*H*g)+u*F0*(1-theta*angprice*(g+(u-R)**2))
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
   for om in (om0,F('.00838')):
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
rows=[
[[0,2,0.43,0],[818503440743,-99953408979,-455385606949,31449615093,292632564968,-162394036833,25917577507,1518645686,-544299171,-48925455179,19204455355,-5202149744,5204453106,-2560645328,310507829,23616518,-3114635270,2756580512,-10134441944,6549628066,2235212951,-3068660001,675850285,-26604560838,-91205955855,-74575431566,323416361048,-202803772112,36677415550,1453994515,8611941571,-7543413949,4339093253,-2850278745,689476846,-1660397486,-2054415655,6730883170,-6707706638,2859828111,-432333430,138422408075,9661138628048],[0, 27285981636580008, 274553673058222, -24331514255262972, -8587876098003976, 9556321049758872, 18408094063470248, -4052531217883152, -16453413371290326, 4209655341341626, 7525801185655864, -2284130741326631, -3010059880295948, 2262696204972460, -591268437430266, 55773570175356, 888779399087190, 6040849265664747, -856916548171829, -14837029061044100, 10635326034203766, 2428575583048212, -6055941448511501, 13516563268604386, -16396263091533780, -85376950770352, 17105565301967668, -17456955359827764, 8884616849514251, -2614269738917262, 428568335809128, -30543463331655, 0, 0, 30036032994654, -290700092070, -242825391616, 6072142882103, -7872045743434, -24825175785211, 69988511953013, -60630709578981, 17808571779464, 369281979579385, 372581642946330, -812335764226296, 2355631386851316, -3149782075661785, 3380199146835614, -7658229536531751, 11680757376748186, -9214867345435998, 3887134174619361, -841361088159736, 73678047926216, -100000000000000000, -100000000000000000, 56031338183464672]],
[[0.43,2,0.44,0.00247],[777136849522,-161625833783,-258025986784,101796889407,-93408471663,210703676284,-159192628161,50199378820,-5803640427,-38956818610,14041257338,-380731203,4401323755,-5719652252,2248861840,-292827558,51551597,645864550,-7401713726,7694958480,-1807692837,-795084729,286528421,-13394808356,-54472186573,-58092116078,114396390763,-41658054354,3678917505,1335658452,9338151322,-6768672773,-2165565826,2696827744,-548455463,-1153282295,-901787561,2048601409,-1965110964,923695612,-152310160,110249281689,12067213844243],[-145021418637952, 22665186174079784, 3025354702866588, -22810714232706388, -18076702041606728, 19001224891786908, 20731911169893444, -9009531389700048, -15893994211982892, 590858672565132, 14540308496842710, -6248742944770222, -2698108184652571, 2749999705308856, -771055536187588, 75340247833982, 918169756646081, 6665391281076931, -3768824380535522, -8800372267117910, 12989470441846754, -6916782937424089, -11687776918070670, 30039940754315720, -17796609306689500, -15934172386766158, 32826800748448144, -24769439479176688, 10742139770572484, -2852104395053521, 436779330452307, -29785160792613, 30000000000000, 0, 1, 5, -25, -11, 122, -129, 34, 0, 0, 357012616993345, 223410764836745, 24009397109377, -79815040871657, -4284021644587250, 15633956381693620, -26817091499691372, 26297273841059752, -15442157351126124, 5362624194717727, -1015136488301095, 80719904488973, -70155426968988032, 434925030599046, 80893231219381744]],
[[0.44,1.96,0.4493,0.00532],[807542269274,-116074859778,-419243723390,34760198797,239415007577,-104508517097,-5254813136,10191915665,-1518736189,-46438554450,16818865823,-7437337296,11501951433,-7447898850,1949386500,-179831819,-2635849117,1638174350,-8987243350,9392948310,-1753973872,-1390186705,441691215,-21996501762,-84918782975,-78146560996,310386344702,-191139721057,34114870529,1281737627,7528765429,-2824389243,-438606479,-862108997,384253356,-1531502733,-1080284416,3177452131,-3647364315,1849419545,-316523193,133744535116,9969550542532],[-107140180548825, 26599032915152472, 1214026803642533, -25116383314364236, -10906754320785240, 10149325386969540, 16795049425210184, 3831429857865026, -18289769592735244, -8151707131305116, 25031697237813892, -15401807829215664, 3672833527006492, -15400773086808, -139581903633916, 17381199411317, 837198112316418, 5655590594448730, -227353921543073, -14572644695594956, 12519601881037908, 5377879787325832, -13268572870390590, 631953834723385, 23852162629011852, -44760513549816816, 47193309155869104, -31680880028218304, 13663150258994072, -3663676781169907, 556628742306376, -36669248295651, 30000000000000, 0, -5, -4, 69, -25, -227, 269, -70, 0, 0, 334726597435606, 408434337714415, -602911091743632, 1511279699426664, -3644270365985887, 3160449628204344, 186376670205227, -2121623728345214, 1512758663676304, -482062000843994, 71447949671406, -3724028179766, -68324484328254744, 440489362704528, 61725695040365680]]
]
for row in rows:assert verify(row)

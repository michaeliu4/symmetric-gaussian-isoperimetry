import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'outer56/vendor'))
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
R=F('3.189')
beta=R-9/R
cf=F(1,384)
anchor=F('.57429374')
@lru_cache(None)
def gf(y):
 series=[(-y*y/2)**i/F(fac(i)) for i in range(850 if y>=4 else 140)]
 pack=lambda x:F(round(10**75*x),10**75)
 return pack(cf*sum(series)),pack(cf*y**10*sum(z/(10+2*i) for i,z in enumerate(series))-anchor) if y!=R else F(0)
gr=gf(R)[0];p=F('.54973359');dstar=F('.38866305')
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
 PA,PB,PC=map(lambda x:F(str(x)),bx[2][:3]);uc=F('2.95');ub=F('3.22');knot=False
 assert b0>0
 if not b0:b0=beta
 n=10;d=9;mu=F('.7');ze=F('.67')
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
 angprice=lam*alpha**2*F('.549734')*F(14,40)
 angpen=F(14,24)*lam/(lam-1)
 us=[r-j*(r-h) for j in range(9)]
 pts=[]
 if knot:
  pts=[(h,F(5,2),F(2)),(R,F(5,2),R),(R,F(3),R),(F(3),F(7,2),F(3))]
 else:pts=[(h,F(5,2),F(2)),(F(5,2),F(7,2),F(3))]
 for y in range(4,19):pts.append((F(y)-F(1,2),min(F(y)+F(1,2),F('17.6')),F(y)))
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
    A1=u*(t*v*(el*u*(H**2-delta)-H)-r*v1*K*H*g)+u*F0*(1-theta*angprice*(PA+PB*(u-uc)+PC*(2/uc-u/uc**2+2*(u-uc)**2/(b1*ub**2)-F('.4'))))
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
   for om in (om0,F('.00643')):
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

def Bv(G,A):return G[:,:len(A.a)]@A.a
def check(row):
 (b0,h,b1,om0,bx),_,_=row;n=10;zeta=F(".67");c,rr,p=bx
 b0,b1,c=map(lambda x:F(str(x)),[b0,b1,c]);uc,ub,mn=F("2.95"),F("3.22"),F(".31");a,x1,x2,y1,y2,b=map(lambda x:F(str(x)),rr)
 C=b1+2/b0
 assert ub**2>=n-1+b1*ub and mn*ub<=1 and mn>0 and uc>0;Z=(c-2)/b0
 f=lambda u: 3*u+1/u-C
 assert 0<a<=x1<x2<y1<y2<=b and f(a)>Z and f(b)>Z and a<1/2 and b>1
 assert f(x1)>=mn>=f(x2) and f(y1)<=mn<=f(y2)
 pA,pa,pd,pg,pq,pj=map(lambda x:F(str(x)),p)
 GA=F(1)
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


rows=[
[[0.36653,2.21,0.38,0,[2.163,[0.173,0.178,0.179,1.87,1.871,1.921],[0.04483749,-0.13191074,-0.01068067,0.23335398,-0.01617123,0.01866824]]],[890573545479,-92701671184,-492339148305,-20519537089,252310953587,8085393076,-104008804601,41603266297,-5039764886,-34911010519,13781398043,-4250257048,4113584679,-2262122686,444654455,-18779831,-963860063,2306852227,-6100916627,3212427409,1596775147,-1815882140,387600381,-25112755529,-92429380738,-85702182195,323319984925,-189714720811,32117713603,930872398,4795609060,-2703453593,-1281132538,908885486,-119437604,-955827195,-1002225698,2889688173,-2977560845,1356415170,-215779856,52860935334,22763220498993],[-46422135740449, 29885410285218856, 13438193055390, -33352865398894732, -12535364779011984, 19797515805077728, 23573535458444748, -91782185813619, -24973917330821088, -10405489167484116, 25872107805162808, -2337758924051458, -11070953611849966, 6741579704473069, -1597791558254754, 140283305326131, 978713945479364, 5930033550994772, -546006426401513, -17718187986599776, 14526505868284328, 6701651116975320, -11488091264839278, -7831459044866199, 18427245251016692, -3732188589174974, -11709270805652484, 11546449580102686, -4969198929977978, 1126230521361361, -127424985182846, 5326650742343, 30000000000000, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 266204143584991, 416928635596401, 46272342973977, 107657834332272, -2127205234549706, 3362822416370883, -866409256071940, -2557562301120514, 2885904115490418, -1316558919356126, 285049071638564, -24147221369508, -63256023327368528, 7599585615560, 56721674260622856]],
[[0.38,2.13,0.39,0,[2.198,[0.177,0.184,0.185,1.802,1.803,1.881],[0.04396354,-0.11281897,0,0.19991118,-0.01443026,0.00845707]]],[872259490316,-118446189693,-467564723050,42578042993,196866503969,-5741138759,-76529214654,31741799804,-3886263891,-33388811888,14269503420,-3899569773,3085882257,-1856362514,439426346,-31983140,-906379582,2065715001,-5153088676,3443789780,187965062,-945772679,228977942,-26724723251,-86341341016,-40966333368,225875090288,-133191928916,22199685047,850007054,4807840276,-3259473142,88170264,71166524,31404399,-815958078,-731906588,1562896683,-1437637605,645351257,-102512318,67402932184,18966327793404],[-552605147030980, 29533124595264864, 922902907706602, -34426346316013336, -13464393910575548, 24296328328771056, 20835160382517300, -6342959259036489, -20020865085195436, -3750604632949966, 17948341836742368, -2201541420124886, -7769065891557782, 4863262213560642, -1163941538684576, 102624012415503, 927072552032711, 5823254001945941, -921293556971704, -14556755107540414, 6855429439643225, 13947697017912806, -8357514039092737, -15722870241181248, 17608351295813180, 3600947790733428, -16583760143048398, 12582531147469838, -4791671169876911, 995791722624286, -103313887512058, 3749955150696, 30000000000000, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 284746190998106, 257482957726431, -271241724819106, 1843388650907611, -2979015779968282, -1207838337000269, 7722158478550190, -9197358691438882, 5511205063139613, -1828540572347266, 319678425727943, -22990836185852, -61258808307275640, 1668499123980411, 61583223085159824]],
[[0.39,2.05,0.4,0.00038,[2.233,[0.178,0.189,0.19,1.756,1.757,1.863],[0.04471749,-0.10462661,0,0.18358242,-0.00742915,0.00477551]]],[868932362668,-112369376613,-482225430802,75312963915,194141444290,-47830386410,-39701385439,19745016165,-2501847395,-31453532451,13911140984,-3846426800,2810956165,-1692909373,413500428,-32367068,-587061766,1969983255,-5120048316,3507664859,128878932,-889719628,211775060,-25845542065,-91499514852,-41163842570,222110903813,-128607944294,21129321418,762183457,4684981898,-3228683201,455609086,-183655272,76532273,-767825835,-678247250,1595932211,-1553831977,689630054,-105882480,73094443566,18048243898537],[-896269993415159, 28763589581618304, 892803828617907, -33268480462812176, -15171954024913182, 23084448536492884, 25970187737309252, -6273236959636541, -27770328228859888, -51409318693425, 21771325410008908, -6085182099683420, -6874676467339268, 5059064775765178, -1276766091547626, 115791609427642, 880306318920245, 6001502841855153, -626024421460131, -14280386605822726, 7206598707064892, 11530825047849020, -9982764271006090, -8011808397556502, 15057064266279222, -4111691211369931, -6982478547766854, 7511460249759110, -3337672598575190, 759652616576558, -81829551734105, 2760242915829, 30000000000000, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 297568977378712, 252180590643419, -775605121702871, 2046152270509482, -1266550776733983, -3007420867628360, 5994417368498895, -4797699608247680, 2070715663393224, -489262057095027, 56278100667208, -2098736400956, -63574500203145760, 2820972680821218, 66304532681415488]],
[[0.4,1.96,0.41034,0.00328,[2.272,[0.18,0.194,0.195,1.712,1.713,1.85],[0.04331594,-0.10620283,0,0.19748433,-0.01580036,0.00966481]]],[826880288996,-202624564175,-384275553736,163426003181,82105915375,-31071784125,-21885876168,11957850044,-1571657732,-31424186418,14816064261,-1479744367,1203081033,-2010141185,807850870,-101011755,-1028876273,881682599,-3740616451,4043888309,-1203201972,-236480787,109540879,-26475715356,-67830424446,7630270109,115384225507,-73376360898,12408602974,584562938,5912421078,-3741507095,-297762631,252490657,24050978,-351247079,-315824127,346082027,-443182201,260733228,-45482245,113523423828,13534951789621],[-2098537560195864, 27516701540503752, 6496906523914132, -35021907012203052, -24509215685186048, 32235148695061504, 30085132659581016, -19203846406215360, -23593438495726184, 10040828517103644, 12173097173389348, -6180214271824517, -2858186158287146, 2802404919453650, -754510181258088, 70258389980318, 873023784403146, 5552393865319838, -3609767335828690, -8334858293122942, 7081452916196958, 5502097445018217, -5293495297510821, -4347892418407260, 4297529466331410, 2172659891483614, -3434945071802549, 743078228500362, 652240712315699, -448113567642401, 108209018251227, -9606942365145, 30000000000000, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 212582690059580, 160310923910833, -178086241906588, 1488524131478096, -2525450219289338, -675089072764497, 4728781482708337, -4525861699741739, 1936060767867174, -372306259055622, 16647606656080, 2390826842619, -68679126601548024, 6818829552664350, 79172433418319872]]]
for row in rows:check(row)
for row in rows:assert verify(row)

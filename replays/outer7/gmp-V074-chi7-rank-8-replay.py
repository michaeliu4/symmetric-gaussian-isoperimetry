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
R=F('2.8425131942320701928118988761091603157514654763730377')
beta=R-7/R
cf=F(1,48)
anchor=F('.57429374095852379425147544998248426891383100697956698350582601393140053')
@lru_cache(None)
def gf(y):
 series=[(-y*y/2)**i/F(fac(i)) for i in range(660 if y>=4 else 140)]
 pack=lambda x:F(round(10**75*x),10**75)
 return pack(cf*sum(series)),pack(cf*y**8*sum(z/(8+2*i) for i,z in enumerate(series))-anchor) if y!=R else F(0)
gr=gf(R)[0];p=R**7*gr;dstar=F('.38866306')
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
 f=r**7*pp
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
 n=8;d=7;mu=F('.7');ze=F('.74');price=F('.043')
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
 angprice=lam*alpha**2*F('.549734')*F(12,32)*price
 angpen=F(12,20)*lam/(lam-1)
 us=[r-j*(r-h) for j in range(9)]
 pts=[]
 if knot:
  pts=[(h,F(5,2),F(2)),(R,F(5,2),R),(R,F(3),R),(F(3),F(7,2),F(3))]
 else:pts=[(h,F(5,2),F(2)),(F(5,2),F(7,2),F(3))]
 for y in range(4,16):pts.append((F(y)-F(1,2),min(F(y)+F(1,2),F('15.3')),F(y)))
 bad=[];depth=0;rd=0;vm=0;count=0
 # precompute radial, phase, K-dependent drift pieces
 common=[]
 for j,u in enumerate(us):
  diff=r-u
  common.append((phi+diff*Pi,dp+diff*Pi1+Pi, Ps+diff*Si,Ps1+diff*Si1+Si,Py+diff*Zi,Py1+diff*Zi1+Zi))
 Rs=[]
 for b in (b0,b1):
  KK=[]
  for K,el in [(0,F(1,6)),(F(1,28),F(13,84)),(F(3,28),F(1,7)),(1,F(1,7))]:
   aa=[]
   for j,u in enumerate(us):
    H=u-b;g=t-u**2;A=t*(1-b*u)+(t-n)*u**2
    M=lambda f,df:A*f-r*g*df
    T=(r-R)**2+r-u if knot else num(1)
    PH,PHr,PS,PSr,PY,PYr=common[j]
    grad=lambda p0,p1:t*g*((p0-r*K*H*p1)**2+u**2*H**2*K*(1-K)*p1**2)
    angvel=grad(PHr,Pi)/40+angpen*2*n*grad(PSr-u*PY,Si)/mu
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

rows=[
[[0,2.05,0.4,0],[833743311928,-120723742906,-421063137760,60106457715,132908759298,23947688083,-75176523312,28284455916,-3324462832,-40703010602,16302359177,-3879725277,3903637894,-2521899806,606961234,-45355150,-1711504675,1411164493,-6918178029,6568167622,-1220645388,-808440167,250065485,-26607692148,-93509552882,-48831326575,262263633142,-158210065679,27065902447,1385978674,7209211525,-5770734668,2352320693,-1319820233,318265977,-1109562087,-1136603780,2623697503,-2478107740,1063981976,-158917581,127952946364,11044392867899],[0, 27204277798478936, 1752085424469412, -28472491717906904, -14228299436930842, 20746005146374552, 17874036035802268, -9020400515455416, -12529165443748578, -254245829797766, 9133264186009492, 289931777831964, -5850648390089638, 3416060008032680, -806343586898030, 71081154890905, 994455752839770, 6041579904989174, -1772667992134628, -11249538552047354, 6897590327366489, 2939814170991297, -429036567559997, 663709784136004, -9003727578401810, 11235455393349954, -4997797886595349, -459201895996781, 1484057241186284, -682017948262601, 141995472169778, -11727636263087, 0, 0, 30000000000000, 0, -2, 2, 15, -15, -24, 36, -12, 338549212660616, 368729276312664, -628452171816793, 1146667033738768, -487105256074024, -1271420652604369, 354658676514918, 2130911954729481, -2499290192313273, 1207742803167755, -278006340673796, 25102434061242, -100000000000000000, -100000000000000000, 63085585247938904]],
[[0.4,1.96,0.41034,0.00328],[799899194024,-144223510765,-292071172153,56007869395,-13339796313,159251628920,-135138832972,42355906298,-4702780026,-37260362504,14041705285,-592570665,3654426925,-4604152945,1727759788,-213371084,-597136172,869460606,-6303616120,6516818550,-1561449858,-555099708,196084310,-20330914416,-56209122994,-59694265786,154781046534,-73012867874,9994386351,1083659562,8174827572,-5149260931,-2505956734,2284538742,-402202682,-884119828,-698472017,1488747579,-1529295776,712552446,-110633588,114623674548,12299196723628],[-221269064304327, 25041096111176448, 2841168513193666, -27331970779065144, -15783236771902734, 22052954549088884, 13619025013544670, -4687771454143907, -12082051283155056, -2685492607545176, 14113163298742354, -8746349400379848, 2215298480542511, -208533574084628, 0, 0, 904158869296535, 6325182715439751, -2469789745858262, -11888223863763316, 5935374094833722, 15142439404823412, -7712777326606091, -23634806138101168, 30259428973432712, -10630943204018068, -2763603873297610, 3143729389112568, -869623147378719, 83222692817021, 0, 0, 30000000000000, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 332453135092775, 127412137291694, -169244016154167, 2137385756931900, -2312359456754804, -10568924769910940, 29633708131736348, -33160591692185760, 20031182581249784, -6855632960974742, 1253452732308980, -95318379454748, -68045781253874640, 677442937464887, 74977797206587376]]]
for row in rows:assert verify(row)

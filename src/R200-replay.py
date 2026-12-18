from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import comb,gcd
from functools import lru_cache
from fractions import Fraction
R,z,t=ring('z,t',QQ)
def q(x):return QQ.convert(Fraction(str(x)))
def r(n,d):return QQ(n,d)
dat={"1":{"L":[[-1659000,-1659000,-1640530,-1603671,-1544766,-1494478,-1259721,-1568889,-524244,-1465043,-320920,-828444,-351714,-337327,-174046,-56302,61083,171637,276385],[0,0,22,526,-761,9999,-9557,20262,27252,-1336,40172,10476,26768,20093,20968,19566,18298,16855,15311]],"R":[[2211080,5982008,9809368,13607368,17502608,21479136,25434032,28906144,31984000],[122488,66904,-16112,-103200,-171512,-211104,-203664,-89904,0]],"DR":8000000,"DL":1000000},"2":{"L":[[-1659000,-1659000,-1616156,-1531043,-1397633,-1247101,-989021,-790353,-578325,-375520,-188032,-11743,152602],[0,0,52,767,3206,4292,17972,12349,17648,16524,16124,15082,13745]],"R":[[1220816,5165096,9346848,13538568,17703920,21874360,25570472,29090696,31942000],[109960,77872,14728,-62272,-117144,-150712,-88888,-70200,0]],"DR":8000000,"DL":1000000},"3":{"L":[[-1659000,-1659000,-1596209,-1469942,-1289270,-1038717,-779956,-543093,-310279,-95407,104120],[0,0,77,1316,3293,11799,12291,14036,13922,13204,12035]],"R":[[728840,4719380,9096535,13475532,17708341,21791763,24976364,27986000],[84245,60865,3178,-72345,-107352,-94668,-50946,0]],"DR":7000000,"DL":1000000},"4":{"L":[[-1659000,-1659000,-1580469,-1423184,-1198594,-905665,-644911,-384251,-143779,78652],[0,0,124,1200,5907,10821,11931,12405,11886,10844]],"R":[[550564,4554322,9008286,13503105,17771019,21814912,25029977,27986000],[75908,57152,6545,-64260,-98056,-79366,-46340,0]],"DR":7000000,"DL":1000000}}

def p4(j,b,s,rt):
 a=dat[str(j)]
 key='R' if rt else 'L'
 c,d=a[key]
 o=s-1 if rt else s; f=2 if rt else 1-s;n=len(c)-1
 P=sum(comb(n,i)*(A+B*b/q(.065))*o**i*f**(n-i) for i,(A,B) in enumerate(zip(c,d)))/a['D'+key]
 return P,(1+s)**n if rt else R.one

@lru_cache(None)
def br(n,a,b,k=0):
 # ordinary Bernstein times choose n,m; unbounded ordinary powers
 p,p0=int(a.numerator),int(a.denominator)
 if b is None:
  return [[comb(j,i)*p**(j-i)*p0**(n-j+i) if i<=j else 0 for j in range(n+1)] for i in range(n+1)],p0**n
 u,u0=int(b.numerator),int(b.denominator)
 v=p0*u0//gcd(p0,u0)
 p*=v//p0;u*=v//u0
 M=[[sum(comb(j,k)*comb(n-j,i-k)*p**(j-k)*u**k for k in range(max(0,i-(n-j)),min(i,j)+1))*v**(n-j) for j in range(n+1)] for i in range(n+1)]
 return M,v**n
def ma(L,tmp,n,elev):
 # rows indexed j; output left matrix product
 v=[]
 for i,row in enumerate(tmp):
  base=comb(n,i) if elev else 1
  scale=comb(n,n//2) if elev else 1
  v.append([sum(a*b for a,b in zip(row,x)) for x in zip(*L)])
 return v
def mi(P,z0,z1,t0,t1,du=0,dv=0):
 nz,nt=P.degrees();nz+=du;nt+=dv
 N,A=P.clear_denoms()
 D=[[int(A.get((j,k),0)) for k in range(nt+1)] for j in range(nz+1)]
 X,d=br(nz,z0,z1);Y,e=br(nt,t0,t1)
 D=ma(D,X,nz,1);D=ma(list(zip(*D)),Y,nt,1)
 if t1 is None: assert min(D[0])>0
 return min(el/((1 if t1 is None else comb(nt,k))*comb(nz,i)*int(N)*d*e) for k,row in enumerate(D) for i,el in enumerate(row))
M=q(1.38)
L=[(.745,.128,.161,.045,.063),(.775,.163,.171,.057,.079),(.795,.186,.176,.066,.092),(.81,.204,.181,.075,.103),(.822,.219,.184,.082,.113),(.831,.231,.187,.088,.121),(.839,.244,.194,.094,.129),(.844,.252,.198,.098,.134)]
Z1=q(.851)-q(.5)/q(1.261)
def sub(cuts):
 return zip(cuts[:-1],cuts[1:])
@lru_cache(None)
def roots(s):
 if s<=1:return q(s),q(s)
 c=int((s**.25)*10**8);l=r(c,10**8);h=l+r(1,10**8)
 assert l**4<=q(s)<=h**4
 return l,h
def build(z0,sl,b,up):
 rt=sl>=1
 X=1 if z0<Z1 else q(.5)+q(1.261)*(q(.851)-z)
 x=X if up else q(.5)
 a=q(.15)-q(1.1)*(X-x) if z0>=q(.70) else q(.05)
 s=t**4 if rt else t
 fL=q(.27)+q(.22)*s+(q(.05)*(1-s/q(.7)) if sl<.7 else 0)+(q(.35)*(s-q(1.025)) if sl>=1.025 else 0)
 # clear s P_L by t^6 on right and h by t^3
 u=t**3 if rt else R.one
 if not rt:
  hL=q(1.28)-q(.155)*s-q(.235)*s*s
  PL=s*s*(q(.128)+q(.010)*s+q(.0699)*s*s)
 else:
  hL=q(.89)
  I=q(1.06)*(q(.75)*q(.89))**2/q(1.655)
  J=(q(.57)**2+q(.0065))/q(1.845)
  t0=q(1.147 if 1.40<=sl<2.1 else (1.32 if sl>=2.1 else 1.04))
  F=q(1.0887529 if 1.40<=sl<2.1 else (1.1878343 if sl>=2.1 else 1.024615))
  assert F**50>=t0**31
  K=q(0.0069854) if sl>=1.025 else 0
  assert (1+K*q(1.845)/(q(.57)**2-q(.22)**2))**200 <=q(1.025)**369
  PL=(1-q(.89)**2+I-J-K)*F*(q(.38)+q(.62)*t/t0)*u*u-I+J*s*s*u*u
 tH=q(2.5) if sl>=2.5 else s;E=tH-q(.075)*tH**2
 hH=(q(1.28)-q(.335)*E)*u
 fH=q(.32)+q(.67)*s
 PH=(q(.67)**2*s*s+q(.335)**2*s*E)*u*u
 be=(z-q(.15))/q(.78);rho=be**2*(q(1.18)-q(.18)*be)
 f=rho*fL+(1-rho)*fH;h=rho*hL+(1-rho)*hH
 PP=rho*PL+(1-rho)*PH
 delta=s*s-1+b*x*s
 D=q(.01)+q(.1)*b
 DP=(rho*((s*s-1)*q(.035)+b*x*s*D)*s**2 if not rt else rho*(delta*D-q(.1)*s*x*(b-q(.15))**2))
 d0=1-b*(q(2.875) if sl>=2.875 else x*s)
 if sl<2.1:
  FF,FD=p4(4,b,s,rt)
  if sl<.7: FF-=q(.00015)*FD
  FF=FF*(1+s*s)+r(2,9)*(q(.30)*b-q(.0225))*FD
  FD=FD*(1+s*s)
 else:FF,FD=(q(1.57)+q(.74)*(s-q(2.1)) if sl<2.5 else q(1.87 if sl<3 else 2.1)),R.one
 if 1.4<=sl<2.10:
  FF+=(q(.59)-q(.26)*s)*(x-q(.50))*FD
 if 1<=sl<2.1 and z0>=q(.745):
  Z,A,D,s1,s2=map(q,max(l for l in L if q(l[0])<=z0))
  if sl<1.4:
   FF=FF*s+((s1 if sl<1.25 else s2)-q(.019))*FD
   FD=FD*s
  else:
   FF=FF*s**3+((A+q(.56)*(x-q(.5))-q(.019))*s*s-D)*FD
   FD=FD*s**3
 N=q(.19)*(x-b)**2
 T=q(.02)*(s-1)**4 if 1<=sl<3 else (q(.11)*s if sl>=3 else 0)
 Y=q(.077)*s*(s-q(2.875)) if sl>=2.875 else 0
 Z3=q(.003)*(s+1)*((s-q(.925))**2 if rt else (s-1)**2+q(.075)**2)
 Q=(s*s-1)*(f*f-q(.49)**2)+(a*b*(q(.1077)*(s*s-1)+q(.974)*(f-q(.49))) if rt else q(.0225)*q(.1084)*(s*s-1)+q(.02205)*(fL-q(.49)))
 J=q(.237)*(1-x) if z0<q(.626) else q(.0526)
 H=Q+DP+2*(f-q(.5211)*(s*z+q(.0225)))**2-q(2.4)*b*s**3*(q(.93)-z)*(x*z-a)-b*s**3*J-N-T-Y-Z3
 return ((FF+FD*H)*u*u-FD*delta*PP)*d0-FD*h*h*(d0*(s*s-1)+b*x*s**3)
sc=[0,.7,1,1.025,1.25,1.4,2.1,2.5,2.875,3,5,10,1000]
zc=[q(.15),q(.25),q(.35),Z1,q(.626),q(.70)]+[q(l[0]) for l in L]+[q(.851)]
for sl,sr in sub(sc):
 results=[]
 for z0,z1 in sub(zc if sl>=3 else [zc[0]]+zc[3:]):
  for b in [.10,.15]:
   for up in [0,1]:
    P=build(z0,sl,q(b),up)
    y=mi(P,z0,z1,roots(sl)[0],roots(sr)[1] if sr<999 else None)
    results.append((y,float(z0),b,up))
 print(sl, min(results),[k for k in results if k[0]<=0][:8],flush=True)
def mn(P,l,r):
 return mi(P,0,1,q(l),q(r))
M=q(1.38)
for z0,z1 in sub([q(.4544),q(.70),q(.81),q(.84),q(.851),q(.875),q(1.175)]):
 a=q(.15);X=q(.50)+q(1.261)*(q(.851)-z)
 if z0>=q(.851):X=q(.50)
 A=M*M*X-a*z*(3*M-2*z*z);B=(M-a*a)*A*A-(M-2*a*a)**2*(M-z*z)**3
 print('cap',float(z0),mi(A,z0,z1,q(0),q(1)),mi(B,z0,z1,q(0),q(1)))
for l,h in [(0,.70),(.7,1),(1,1.40),(1.4,2.1),(2.1,2.5),(2.5,3),(3,None)]:
 V=[]
 for b in map(q,[.1,.15]):
  for j in [1,2,3,4]:
   if j==4 and l<2.1:continue
   v,d=p4(j,b,t,l>=1)
   w,e=p4(4,b,t,l>=1)
   if l<2.1:
    P=v*e-w*d
    if l==0:P+=q(.00015)*d*e
    if l==1.4:P-=(q(.59)-q(.26)*t)*d*e*q([.5,.207107,.077351][j-1])
   elif l==2.1:P=v-d*(q(1.57)+q(.74)*(t-q(2.1)))
   else:P=v-d*q(1.87 if l==2.5 else 2.1)
   V.append((mi(P,0,1,q(l),q(h) if h else None),j,float(b)))
 print('rad',l,min(V))

from sympy.polys.rings import ring
from sympy.polys.domains import QQ as Q
from fractions import Fraction as F
from functools import lru_cache
from math import comb
R,z,t,a,l=ring('z,t,a,l',Q)
def q(x):return Q.convert(F(str(x)))
@lru_cache(None)
def wt(i,n,j,L,H):
 return sum(comb(i,k)*L**(i-k)*(H-L)**k*Q(comb(j,k),comb(n,k)) for k in range(min(i,j)+1))
def cert(B,ran):
 v=dict(B);D=B.degrees()
 for i in reversed(range(4)):
  L,H=map(q,ran[i]);w={}
  for m,c in v.items():
   for j in range(D[i]+1):
    n=m[:i]+(j,)+m[i+1:]
    w[n]=w.get(n,0)+c*wt(m[i],D[i],j,L,H)
  v=w
 return min(v.values()),min(c for m,c in v.items() if m[1]>=0),min((c,m) for m,c in v.items())[1]


for zL,zH in [(.25,.45),(.45,.58),(.58,.65),(.65,.82)]:
 for aL,aH,M in [(.125,.20,q(1.302)+0*a),(.20,.213,q(1.302)+0*a),(.213,.221,q(1.291)-q(.95)*(a/q(.25342)-q(.84))),(.221,.229,q(1.256)-q(1.35)*(a/q(.25342)-q(.87))),(.229,.25,q(1.207)-q(1.8)*(a/q(.25342)-q(.90)))]:
  U=q(.608)+q(1.24)*(q(.8)-z)+(a-q(.20) if aL<.20 and zL>=.65 else 0) if zL>=.65 else q(.830)-q(.85)*(z-q(.60))+((a-q(.20)) if aL<.20 and zL>=.58 else 0)
  T=M*M*U-a*z*(3*M-2*z*z)
  B=T*T*(M-a*a)-(M-2*a*a)**2*(M-z*z)**3
  CC=[cert(P2,[(zL,zH),(0,1),(aL,aH),(0,1)])[0] for P2 in [T,B]]
  assert min(CC)>0, (zL,aL,CC)
  print(zL,aL,*map(float,CC))
dat={"1":{"L":[[-1659000,-1659000,-1640530,-1603671,-1544766,-1494478,-1259721,-1568889,-524244,-1465043,-320920,-828444,-351714,-337327,-174046,-56302,61083,171637,276385],[0,0,22,526,-761,9999,-9557,20262,27252,-1336,40172,10476,26768,20093,20968,19566,18298,16855,15311]],"R":[[2211080,5982008,9809368,13607368,17502608,21479136,25434032,28906144,31984000],[122488,66904,-16112,-103200,-171512,-211104,-203664,-89904,0]],"DR":8000000,"DL":1000000},"2":{"L":[[-1659000,-1659000,-1616156,-1531043,-1397633,-1247101,-989021,-790353,-578325,-375520,-188032,-11743,152602],[0,0,52,767,3206,4292,17972,12349,17648,16524,16124,15082,13745]],"R":[[1220816,5165096,9346848,13538568,17703920,21874360,25570472,29090696,31942000],[109960,77872,14728,-62272,-117144,-150712,-88888,-70200,0]],"DR":8000000,"DL":1000000},"3":{"L":[[-1659000,-1659000,-1596209,-1469942,-1289270,-1038717,-779956,-543093,-310279,-95407,104120],[0,0,77,1316,3293,11799,12291,14036,13922,13204,12035]],"R":[[728840,4719380,9096535,13475532,17708341,21791763,24976364,27986000],[84245,60865,3178,-72345,-107352,-94668,-50946,0]],"DR":7000000,"DL":1000000},"4":{"L":[[-1659000,-1659000,-1580469,-1423184,-1198594,-905665,-644911,-384251,-143779,78652],[0,0,124,1200,5907,10821,11931,12405,11886,10844]],"R":[[550564,4554322,9008286,13503105,17771019,21814912,25029977,27986000],[75908,57152,6545,-64260,-98056,-79366,-46340,0]],"DR":7000000,"DL":1000000}}
# s=t, z support
from fractions import Fraction as Fr
def fits(j,b,right):
 d=dat[str(j)]
 key='R' if right else 'L'
 aa,bb=d[key]
 n=len(aa)-1
 x0=t-1 if right else t
 x1=R(2) if right else 1-t
 A=sum((q(m)+b/q(.065)*q(nu))*comb(n,i)*x0**i*x1**(n-i) for i,(m,nu) in enumerate(zip(aa,bb)))/d['D'+key]
 if right:A*= (1+t)**(8-n)
 return A
@lru_cache(None)
def pu(v,num,den,up=True):
 v=q(v)
 a=Q(1,1)/v**(-num) if num<0 else v**num
 scale=10**10
 lo,hi=0,scale
 while Q(hi,scale)**den<a:hi*=2
 while hi>lo+1:
  w=(lo+hi)//2
  if Q(w,scale)**den<a:lo=w
  else:hi=w
 return Q(hi if up else lo,scale)
def lin(lo,hi):
 l,h=q(lo),q(hi);a,b=q(.89)*pu(lo,-7,10),q(.89)*pu(hi,-7,10)
 return a+(b-a)*(t-l)/(h-l)
def mid(x,b,l,h,sl,kind,cp):
 left=h<=1
 v=(z-q(.25))/q(.71)
 r=v*v*(1+(q(.18)+q(.4)*v+q(.30)*v**4)*(1-v))
 fH=q(.390)+q(.67)*t+(q(.065)*(t-q(1.18)) if l>=1.18 else 0)
 hH=q(1.28)-q(.35)*(t-q(.125)*t*t)
 pH=q(.67)**2*t*t+((q(.735)**2-q(.67)**2)*t*(t-q(1.18)) if l>=1.18 else 0)+q(.35)**2*t*(t-q(.125)*t*t)
 fL=q(.27)+q(.22)*t
 if h<=.70:fL+=q(.12)*(1-t/q(.70))
 if l>=1.015:fL+=q(.35)*(t-q(1.015))
 if l>=1.18:fL+=q(.08)*(t-q(1.18))
 if left:
  hL=q(1.28)-q(.155)*t-q(.235)*t*t
  pL=t*t*(q(.128)+q(.010)*t+q(.0699)*t*t+q(.034)*t*(t-1))
 elif not left:
  hL=lin(l,h)
  I=q(1.06)*q(.623)**2/q(1.58)
  delay=[(d,m) for d,m in [(1.015,q(.57)**2-q(.22)**2),(1.18,q(.65)**2-q(.57)**2)] if l>=d]
  J=(q(.22 if l<1.015 else (.57 if l<1.18 else .65))**2+q(.0065))/q(1.82)
  C=q(.2079)+I-J-sum(m*(pu(d,91,50,False)-1)/q(1.82) for d,m in delay)
  u=(q(l)+q(h))/2
  A=q(.82)*C*pu(u,9,50)-q(2.4)*I*pu(u,-7,5,False)
  D=q(.18)*C*pu(u,-41,50)+q(1.4)*I*pu(u,-12,5)
  pL=A+D*t+J*t*t
 f=r*fL+(1-r)*fH
 hh=r*hL+(1-r)*hH
 pp=r*pL+(1-r)*pH-q(.19)*r*(1-r)*t*(t if left else 1)
 m2=t*t if left else R.one
 if h<=.881:pp-=q(.010)*r*(1-r)*t*t
 if h<=.881:pp-=q(.080)*r*m2
 elif l>=1:pp-=q(.052)*r*m2
 else:pp-=q(.052)*r*m2
 V=-(t*t-1+b*x*t)*pp
 if left and h>.881:V-=(q(.028)+q(.010)*(1-r))*(1-t*t)*r*t*t
 V+=(t*t-1)*(f*f-q(.4827 if left else .49)**2)
 if left: V-=q(.00646)+q(.0256)*r*(1-t*t)
 V+=2*(f-q(.515)*(t*z+q(.064516)))**2
 A=q(.125) if sl<.58 else q(.20)+x-q(.830)+q(.85)*(z-q(.6)) if sl<.65 else q(.20)+x-q(.608)-q(1.24)*(q(.8)-z)
 if l>=1:V+=q(.9654)*b*A*(f-q(.49))
 V-=q(2.4)*b*t**3*(q(.96)-z)*(x*z-A)
 V-=q(.19)*(x-q(.258198))**2+(q(.02) if cp<1 else q(0))+b*q(1.225)*q(.36)*(Q(4,27) if cp<1 or sl>=.58 else q(.667)*(1-x))*t**3
 V-=q(.003)*(1+t)*((t-1)**2 if h<=.940 else (t-q(.88))**2)
 V-=q(.011)
 if not left:V-=q(.02)*(t-1)**4
 
 if l>=1.40:V-=q(.08)*t*(t-(4-x)/3)
 if sl>=.65 and l>=1.18:V+=q(.027)*((t-q(1.18)) if h<=1.55 else q(.37))*(t*z*(t*t-1))
 d=1-b*t*q(cp) if l<1.40 else 1-b
 if l>=.881:V-=q(.000245)*t**3*(b*t+(t*t-1 if l>=1 else 0))
 V-=hh*hh*(t*t-1)
 den=(1+t)**8 if not left else R.one
 V=(V*d-b*t**3*x*hh*hh)*den
 out=[]
 for j in ([1,2,3,4] if cp==1 else [2,3]):
  g=fits(j,b,not left)
  # R251 correction debit
  Z=V+(g-q(.0043 if left else .0106)*den)*d
  m=cert(Z,[(sl,kind),(l,h),(0,1),(0,1)])
  out.append((float(m[0]),j,m[2]))
 return min(out)
vals=[0,.70,.881,.940,1,1.015,1.18,1.40,1.55,1.60,1.80,2.10,2.35,2.40]
for cp in [1]:
 for l,h in zip(vals,vals[1:]):
  out=[]
  cuts=[.25,.58,.65,.72,.742] if cp<1 else [.25,.45,.58,.65]
  for sl,sh in zip(cuts,cuts[1:]):
   U=q(.608)+q(1.24)*(q(.8)-z) if sl>=.65 else q(.830)-q(.85)*(z-q(.60))
   ends=[q(0.68 if cp<1 else .50)]
   if (cp<1 and sl<.72) or (cp==1 and sl<.45):ends.append(q(.7072 if cp<1 else 1))
   if (cp<1 and sl>=.65) or (cp==1 and sl>=.45):ends.append(U)
   if sl==.65 and cp<1:ends.pop()
   for i,x in enumerate(ends):
    for b in [q(.25083),q(.25342)]:
     m=mid(x,b,l,h,sl,sh,cp)
     out.append((m[0],sl,i,float(b),m[1],m[2]))
  assert min(out)[0]>0, (l,h,min(out))
  print(cp,l,min(out),flush=True)

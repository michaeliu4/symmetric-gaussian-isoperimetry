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


for zL,zH in [(.2,.5),(.5,.65),(.65,.76),(.76,.96)]:
 for aL,aH,M in [(.075,.16,q(1.323)+0*a),(.16,.2,q(2.0292)-q(4.4)*a)]:
  U=q(.56)+q(1.24)*(q(.8)-z)+(a-q(.16) if aL<.1 and zL>=.65 else 0)
  T=M*M*U-a*z*(3*M-2*z*z)
  B=T*T*(M-a*a)-(M-2*a*a)**2*(M-z*z)**3
  print(zL,aL,*[float(cert(P2,[(zL,zH),(0,1),(aL,aH),(0,1)])[0]) for P2 in [T,B]])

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
 v=(z-q(.20))/q(.76)
 r=v*v*(1+(q(.18)+q(.4)*v+q(.30)*v**4)*(1-v))
 fH=q(.345)+q(.735)*t
 hH=q(1.28)-q(.32)*(t-q(.1)*t*t)
 pH=q(.735)**2*t*t+q(.32)**2*t*(t-q(.10)*t*t)
 fL=q(.27)+q(.22)*t
 if h<=.70:fL+=q(.075)*(1-t/q(.70))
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
 if h<=.90:pp-=q(.010)*r*(1-r)*t*t
 if h<=.90:pp-=q(.0565)*r*m2
 elif l>=1:pp-=q(.0319)*r*m2
 else:pp-=q(.0319)*r*m2
 V=-(t*t-1+b*x*t)*pp
 if left and h>.90:V-=(q(.0246)+q(.010)*(1-r))*(1-t*t)*r*t*t
 V+=(t*t-1)*(f*f-q(.485 if left else .49)**2)
 if left: V-=q(.0057)
 V+=2*(f-q(.514)*(t*z+q(.04)))**2
 A=q(.075) if sl<.65 else q(.16)+x-q(.56)-q(1.24)*(q(.8)-z)
 V-=q(2.4)*b*t**3*(q(.96)-z)*(x*z-A)
 V-=q(.19)*(x-q(.15))**2+q(.02)+b*q(.95)*q(.36)*Q(4,27)*t**3
 V-=q(.003)*(1+t)*((t-1)**2 if h<=.95 else (t-q(.9))**2)
 if not left:V-=q(.02)*(t-1)**4
 d=1-b*t*q(cp)
 V-=hh*hh*(t*t-1)
 den=(1+t)**8 if not left else R.one
 V=(V*d-b*t**3*x*hh*hh)*den
 out=[]
 for j in ([1,2] if cp==1 else [2,3]):
  g=fits(j,b,not left)
  # omit favorable b^2 term, bound adverse by .001
  Z=V+(g-q(.001)*den)*d
  m=cert(Z,[(sl,kind),(l,h),(0,1),(0,1)])
  out.append((float(m[0]),j,m[2]))
 return min(out)
vals=[0,.7,.90,.95,1,1.015,1.18,1.4,1.60,1.80,2.1,2.5]
for cp in [.90,1]:
 for l,h in zip(vals,vals[1:]):
  out=[]
  cuts=[.2,.65,.682,.752] if cp<1 else [.2,.45,.65,.682]
  for sl,sh in zip(cuts,cuts[1:]):
   U=q(.56)+q(1.24)*(q(.8)-z)
   ends=[q(.62 if cp<1 else .707)]
   if (cp<1 and sl<.682) or (cp==1 and sl<.45):ends.append(q(.7072 if cp<1 else 1))
   if (cp<1 and sl>=.65) or (cp==1 and sl>=.45):ends.append(U)
   if sl==.65 and cp<1:ends.pop()
   for i,x in enumerate(ends):
    for b in [q(.15),q(.2)]:
     m=mid(x,b,l,h,sl,sh,cp)
     out.append((m[0],sl,i,float(b),m[1],m[2]))
  print(cp,l,min(out),flush=True)

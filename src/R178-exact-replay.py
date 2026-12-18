# Optional whole-rectangle Bernstein coefficient arithmetic for R178 (Python 3, SymPy).

from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import comb
from fractions import Fraction
from functools import lru_cache
R,b,x,z=ring('b,x,z',QQ)
def n(v): return QQ.convert(Fraction(str(v)))
@lru_cache(None)
def wt(i,j,D,l,r):
 if r==None:return comb(i,j)*l**(i-j) if j<=i else 0
 return sum(comb(i,k)*l**(i-k)*(r-l)**k*QQ(comb(j,k),comb(D,k)) for k in range(min(i,j)+1))
def mini(F,m,ran):
 L=dict(F)
 for axis in reversed(range(3)):
  l,r=ran[axis]; y=m[axis]
  l=n(l);r=n(r) if r is not None else None
  G={}
  for key,v in L.items():
   i=key[axis];assert i<=y
   for j in range(y+1):
    a=wt(i,j,y,l,r)
    if a:
     k=key[:axis]+(j,)+key[axis+1:]
     G[k]=G.get(k,0)+v*a
  L=G
 return min(L.values()) if len(L)==(m[0]+1)*(m[1]+1)*(m[2]+1) else min(0,min(L.values()))

rows={"1":{"L":[[-1659000,-1659000,-1640530,-1603671,-1544766,-1494478,-1259721,-1568889,-524244,-1465043,-320920,-828444,-351714,-337327,-174046,-56302,61083,171637,276385],[0,0,22,526,-761,9999,-9557,20262,27252,-1336,40172,10476,26768,20093,20968,19566,18298,16855,15311]],"R":[[2211080,5982008,9809368,13607368,17502608,21479136,25434032,28906144,31984000],[122488,66904,-16112,-103200,-171512,-211104,-203664,-89904,0]],"DR":8000000,"DL":1000000},"2":{"L":[[-1659000,-1659000,-1616156,-1531043,-1397633,-1247101,-989021,-790353,-578325,-375520,-188032,-11743,152602],[0,0,52,767,3206,4292,17972,12349,17648,16524,16124,15082,13745]],"R":[[1220816,5165096,9346848,13538568,17703920,21874360,25570472,29090696,31942000],[109960,77872,14728,-62272,-117144,-150712,-88888,-70200,0]],"DR":8000000,"DL":1000000},"3":{"L":[[-1659000,-1659000,-1596209,-1469942,-1289270,-1038717,-779956,-543093,-310279,-95407,104120],[0,0,77,1316,3293,11799,12291,14036,13922,13204,12035]],"R":[[728840,4719380,9096535,13475532,17708341,21791763,24976364,27986000],[84245,60865,3178,-72345,-107352,-94668,-50946,0]],"DR":7000000,"DL":1000000},"4":{"L":[[-1659000,-1659000,-1580469,-1423184,-1198594,-905665,-644911,-384251,-143779,78652],[0,0,124,1200,5907,10821,11931,12405,11886,10844]],"R":[[550564,4554322,9008286,13503105,17771019,21814912,25029977,27986000],[75908,57152,6545,-64260,-98056,-79366,-46340,0]],"DR":7000000,"DL":1000000}}
def test(j,side,bval=None):
 b=n(bval)
 X=n([0,1,.707107,.577351,.5][j])
 Y=n([0,.655,.763,.827,.827][j])
 v=x; r=((v-n(.065))/n(.865))**2
 s=z if side=='L' else 1+z
 y=s-1
 S=s+1; u=b*X; q=s*s
 A,Ar=rows[str(j)][side]; g=len(A)-1; div=rows[str(j)]['D'+side]
 T=s if side=='L' else y
 Tg=1-s if side=='L' else 2
 Td=1 if side=='L' else S**g
 F=sum(comb(g,i)*(a+b*n1/n(.065))*T**i*Tg**(g-i) for i,(a,n1) in enumerate(zip(A,Ar)))/div
 a,e,c,l,jj=map(n,[.905,.49,.22,1.0015,.57])
 hH=n(1.28)-n(.25)*s; fH=n(.27)+n(.67)*s; pH=n(.5239)*q
 if side=='L':
  hL=a+n(.14)*(1-s)+n(.235)*(1-q);hd=pd=1
  fL=e+c*y
  pL=q*(n(.083)+n(.043)*s+n(.054975)*q)
  dx=(q-1)*n(-.010)*q+u*s*n(.002)*q
  D=S*(y*y+n(.00106))
  qf=n(.4895)**2
  Tcost=0
 else:
  hd=1+n(.875)*y; hL=a*(1+n(.125)*y)
  fL=e+jj*y-n(.0053)
  L=1+n(.6)*y;R0=1+n(1.25)*y;pd=L*R0
  h1=n(1.06)*(n(.75)*a)**2/n(1.7)
  h2=(jj*jj+n(.0065))/n(1.8)
  pL=(1-a*a+h1-h2)*(1+n(.8)*y+n(.04)*y*y)*R0-h1*(1-n(.25)*y)*L+h2*q*pd
  dx=(q-1+u*s)*n(.002)*pd
  D=S*(y+n(.0325))**2
  qf=e*e
  Tcost=n(.02)*y**4
 p=r*pL+(1-r)*pd*pH
 h=r*hL+(1-r)*hd*hH
 f=r*fL+(1-r)*fH
 d=1
 Rad=(q-1)*(f*f-qf)-n(.001)+2*(f-n(.510)*(s*v+n(.004225)))**2-n(2.4)*b*s**3*(n(.93)-v)*v*X-b*s**3*n(.0871)*X-n(.10)*(X-n(.066))**2-n(.0043)*D-Tcost
 L=(F+Td*Rad)*d*pd*hd**2 - Td*((q-1+u*s**3/n(.889))*h*h*pd+((q-1+u*s)*p+r*dx)*d*hd**2)
 if side=='R':L/=2**g
 m=[0,4,20]
 bounds=[(0,1),(.065,Y),(0,1 if side=='L' else .7)]
 l=mini(L,m,bounds)
 print(j,side,bval,m,float(l))
   
for j in [4,3,2,1]:
 for side in ['L','R']:
  for bv in [0,.065]:test(j,side,bv)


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


dat={"1":{"L":[[-1659000,-1659000,-1640530,-1603671,-1544766,-1494478,-1259721,-1568889,-524244,-1465043,-320920,-828444,-351714,-337327,-174046,-56302,61083,171637,276385],[0,0,22,526,-761,9999,-9557,20262,27252,-1336,40172,10476,26768,20093,20968,19566,18298,16855,15311]],"R":[[2211080,5982008,9809368,13607368,17502608,21479136,25434032,28906144,31984000],[122488,66904,-16112,-103200,-171512,-211104,-203664,-89904,0]],"DR":8000000,"DL":1000000},"2":{"L":[[-1659000,-1659000,-1616156,-1531043,-1397633,-1247101,-989021,-790353,-578325,-375520,-188032,-11743,152602],[0,0,52,767,3206,4292,17972,12349,17648,16524,16124,15082,13745]],"R":[[1220816,5165096,9346848,13538568,17703920,21874360,25570472,29090696,31942000],[109960,77872,14728,-62272,-117144,-150712,-88888,-70200,0]],"DR":8000000,"DL":1000000},"3":{"L":[[-1659000,-1659000,-1596209,-1469942,-1289270,-1038717,-779956,-543093,-310279,-95407,104120],[0,0,77,1316,3293,11799,12291,14036,13922,13204,12035]],"R":[[728840,4719380,9096535,13475532,17708341,21791763,24976364,27986000],[84245,60865,3178,-72345,-107352,-94668,-50946,0]],"DR":7000000,"DL":1000000},"4":{"L":[[-1659000,-1659000,-1580469,-1423184,-1198594,-905665,-644911,-384251,-143779,78652],[0,0,124,1200,5907,10821,11931,12405,11886,10844]],"R":[[550564,4554322,9008286,13503105,17771019,21814912,25029977,27986000],[75908,57152,6545,-64260,-98056,-79366,-46340,0]],"DR":7000000,"DL":1000000}}
def B(aa,t):
 n=len(aa)-1
 return sum(a*comb(n,i)*t**i*(1-t)**(n-i) for i,a in enumerate(aa))
for jj,L in dat.items():
 j=int(jj);q=QQ(1,j);base={1:'1',2:'.7071067811',3:'.5773502691',4:'.5'}[j];X=n(base)
 delta=QQ(65,1000)*b
 for key in ['L','R']:
  nn=len(L['L'][0])-1;mm=len(L['R'][0])-1
  g=(B(L[key][0],z)+b*B(L[key][1],z))*QQ(1,L['D'+key])
  F=g.diff(z);H=F.diff(z)
  if key=='L':
   p=1+z*z
   R=delta*p+2*x*z
   test=(4*p**2-n(.0213)*delta*R)+q*(p*z*z*H+2*z*F)-(p**3*F.exquo(z)+delta*x*(z*z-1)*p*F)-(p**2+delta*R)*g
   width=n(.03)*p**2-n(.02728)*delta*R-test
   c=n('.005')*delta**2/n('.0225')
   r0= -p**3+6*q*z*z*(1-z*z)-2*delta*x*z*p*(z*z-1)+delta*R*p
   test=test*p**2-c*r0
   width=n('.040')*p**4-n(.02728)*delta*R*p**2-test
   m=nn+4
  else:
   y=1-z;v=1+z;p=v*v+y*y;R=delta*p+2*x*v*y
   test=4*(v*p**2-n(.005325)*delta*v*y*y*R)+q*(p*v**3*y*y*(y*y*H*QQ(1,4)-y*F*QQ(1,2))+v*v*y**5*F)-(p**3*y*QQ(1,2)+delta*x*v*(v*v-y*y)*p*y*y*QQ(1,2))*F-v*(p*p+delta*y*y*R)*g
   width=n(.03)*v*p**2-n(.02728)*delta*v*y*y*R-test
   c=n('.005')*delta**2/n('.0225')
   r0= v*(-p**3*y**2+6*q*v*v*(y*y-v*v)*y**4-2*delta*x*v*p*(v*v-y*y)*y**3+delta*R*p*y**4)
   test=test*p**2-c*r0
   width=n('.040')*v*p**4-n(.02728)*delta*v*y*y*R*p**2-test
   m=mm+4
  for nd in ([2] if key=="R" else [{1:16,2:4,3:4,4:2}[j]]):
   lo=[]
   for t in [test+delta**2*n(.15)*(p**2+delta*R)*p**2 if key=="L" else test+delta**2*n(.15)*v*(p**2+delta*R*y*y)*p**2]:
    lo.append(float(min(mini(t,[6,1,m+8],[("25083/6500","12671/3250"),(str(base),{1:"1.0000000001",2:".7071067812",3:".5773502692",4:".5000000001"}[j]),(str(i/nd),str((i+1)/nd))]) for i in range(nd))))
   print(j,key,nd,lo,flush=True)
   
   


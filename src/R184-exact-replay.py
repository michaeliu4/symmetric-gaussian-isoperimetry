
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


dat={"L":[[[-1657000,-1657000,-1605762,-1504170,-1349698,-1179346,-938476,-762589,-524790,-332199,-138136,43931],[0,0,243,3440,-4982,31152,-16921,39889,6136,17028,16270,15236]],[[-1657000,-1657000,-1605716,-1502853,-1352115,-1164414,-928889,-725001,-500575,-298446,-104100,77552],[0,0,277,611,8612,5714,23048,15550,21572,20898,19912,18640]]],"R":[[[351448,4356922,8826665,13467871,17902543,22039731,26151086,29040557,31941336],[121888,99140,37260,-67255,-113574,-52916,-453857,-32417,-23618]],[[620416,4616760,8998604,13495064,17653086,22340090,25147193,29289882,32032033],[149120,121136,54723,-79618,120700,-499360,579369,-299040,-113378]]]}
def bern(aa):
 m=len(aa)-1
 return sum(a*comb(m,i)*z**i*(1-z)**(m-i) for i,a in enumerate(aa))
for flag in [0,1]:
 A,B=dat[['L','R'][flag]]
 t=(x-n(.38))*QQ(25,3)
 g=((1-t)*(bern(A[0])+10*b*bern(A[1]))+t*(bern(B[0])+10*b*bern(B[1])))*QQ(1,8000000 if flag else 1000000)
 F=g.diff(z);H=F.diff(z)

 if not flag:
  p=1+z*z
  R=b*p+2*x*z
  test=(4*p**2-n(.003408)*b*R)+x*x*(p*z*z*H+2*z*F)-(p**3*F.exquo(z)+b*x*(z*z-1)*p*F)-(p**2+b*R)*g
 else:
  y=1-z;v=1+z;p=v*v+y*y;R=b*p+2*x*v*y
  test=4*(v*p**2-n(.000852)*b*v*y*y*R)+x*x*(p*v**3*y*y*(y*y*H*QQ(1,4)-y*F*QQ(1,2))+v*v*y**5*F)-(p**3*y*QQ(1,2)+b*x*v*(v*v-y*y)*p*y*y*QQ(1,2))*F-v*(p*p+b*y*y*R)*g
 print(test.degrees())
 for nd in ([2] if flag else [4]):
  mids=[]
  for i in range(nd):
   bound=mini(test,[5,6,22],[(.065,.10),(.38,.50),(str(i/nd),str((i+1)/nd))]);mids.append(float(bound))
  print(nd,mids)
  assert min(mids)>0

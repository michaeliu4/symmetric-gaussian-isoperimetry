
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


dat={"L":[[[-1657000,-1657000,-1605686,-1503256,-1353955,-1171553,-962761,-759338,-546506,-347585,-154503,27704],[0,0,228,1420,3189,7780,9919,12020,13613,13679,13381,12636]],[[-1657000,-1657000,-1605654,-1503467,-1352307,-1170044,-951463,-746645,-532633,-329530,-136676,45725],[0,0,217,1973,2400,13541,6677,19965,14559,16404,15900,14920]]],"R":[[[221632,4230186,8743121,13458632,17980308,22058178,26055709,29017716,31949840],[101088,84698,36687,-39705,-89077,98016,-365036,120600,29800]],[[365800,4378622,8854617,13489075,17973957,22086631,25949904,29022312,31945752],[119360,97800,39010,-49119,-135788,-40878,-266809,82286,36088]]]}
def bern(aa):
 m=len(aa)-1
 return sum(a*comb(m,i)*z**i*(1-z)**(m-i) for i,a in enumerate(aa))
for flag in [0,1]:
 A,B=dat[['L','R'][flag]]
 t=(x-n(.30))*QQ(25,2)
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
 for nd in ([4] if flag else [4]):
  mids=[]
  for j in [.30,.34]:
   for i in range(nd):
    bound=mini(test,[5,6,22],[(.065,.10),(str(j), n(j)+n(.04)),(str(i/nd),str((i+1)/nd))]);mids.append(float(bound))
  print(nd,mids)
  

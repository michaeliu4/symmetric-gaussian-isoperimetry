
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



AA=[[.01809,4.02764,1.55865,-2.17413,.82572,-.32752],[.18983,-.00269,-2.01968,1.17428,3.85532,-3.44326],[.29849,-.31753,-.45843,-.09059,-.69233,1.26039]]
g=sum(z**i*(n(AA[0][i])+(x-n(.35))*n(AA[1][i])+b*n(AA[2][i])) for i in range(6))
F=g.diff(z);H=F.diff(z)
y=1-z;v=1+z;p=v*v+y*y;R=b*p+2*x*v*y
test=4*(v*p**2-n(.000852)*b*v*y*y*R)+x*x*(p*v**3*y*y*(y*y*H*QQ(1,4)-y*F*QQ(1,2))+v*v*y**5*F)-(p**3*y*QQ(1,2)+b*x*v*(v*v-y*y)*p*y*y*QQ(1,2))*F-v*(p*p+b*y*y*R)*g
def val(f,u):
 return sum(k*b**i*x**j*u**r for (i,j,r),k in f.items())
print(test.degrees())
anch=n(.26)*(x-n(.10))**2+n(.945)*b*x-val(g,0)
print(anch)
for anchor in [anch,4-val(g,1)]:
 print([float(mini(anchor,[2,5,1],[(.065,.10),(l,l+n(.1)),(0,1)])) for l in map(n,[.1,.2,.3,.4])])
for D in [2]:
 print(D,[float(mini(test,[4,6,20],[(.065,.10),(l,l+n(.1)),(str(i/D),str((i+1)/D))])) for l in map(n,[.1,.2,.3,.4]) for i in range(D)])
for j,L,M in [(n(1.05),QQ(7,27),QQ(1,3)),(n(.79),QQ(1,3),QQ(3,7))]:
 expr=y*(g-n(1.12)-n(.085)*(x-n(.10))-n(.18)*(b-n(.065))-n(.315))-j*(v-2*y)
 print(float(mini(expr,[1,1,6],[(.065,.10),(.10,.50),(L,M)])))

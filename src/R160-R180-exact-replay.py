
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

from itertools import product
v=z
for name,TP,UP,ZP,TA,TN in [
 ("R160",[3.69,4.251],[5.47,5.663],[0,.12],[10.90,.47,.97],[3.08,.52,.50,3.23]),
 ("R180",[3.87,4.041],[5.39,5.66],[0,.178],[10.90,.294,.768],[3.12,.451,.398,3.39])]:
 CA=[(0,.5),(.5,.75),(.75,1)]
 vr=[(0,1),(.75,.6614),(.85,.52678),(.94,.3411),(1,0)]
 A1=[];N1=[]
 for Ts,Us,Zs in product(TP,UP,ZP):
  T,U,Z=map(n,[Ts,Us,Zs])
  A=-U*v*(6-35*v*v+35*v**4)-12*Z*v*v*(2-9*v*v+8*v**4)
  N=v*(2*(4*v*v-3)*T-U*v*(2-19*v*v+20*v**4)-2*Z*(3-19*v*v+18*v**4))
  A1.append([(mini(n(12.5)-A,[0,0,6],[(0,1),(0,1),cut])) for cut in CA])
  N1.append([(mini(n(10.3)*(n(r)+(z-n(w))*(n(s)-n(r))/(n(t)-n(w)))-N,[0,0,6],[(0,1),(0,1),(w,t)])) for (w,r),(t,s) in zip(vr,vr[1:])])
 for vals,bounds in ((A1,TA),(N1,TN)):
  minima=[min(col) for col in zip(*vals)]
  print(name,[float(v) for v in minima])
  assert all(v>=n(t) for v,t in zip(minima,bounds))

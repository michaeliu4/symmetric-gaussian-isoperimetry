
from math import comb
import sympy as S
from sympy import Rational as Q
def f(x):return Q(str(x))
def clock():
 u=S.Symbol('u')
 R=1-u
 ptab=[[247231,1001284,4976826,7378523993,-12195504855,14635794227,-16361333536,12433294891,-6268155284],
 [377380,1511029,7526895,-7597126934,10498119357,-13023910705,14781722876,-10469849511,5255134942],
 [178314,713971,3556505,21651777,-20796190115,6210715589,-26922849325,21041395470,-28625840298],
 [761493,3084045,15329075,62056823,14462676641,-18249283898,15391590194,-9781894207,-1904406842]]
 for j,v in enumerate(ptab):
  a,x,b=map(f,[.2581,.2495,.262] if j in (0,3) else [.1987,.2581,.2591])
  h=R+4*x*u; ha=R+4*a*u; hc=R+4*f(.2581)*u
  p=sum(Q(c,10**9)*u**k for k,c in enumerate(v))
  H=(4*u*h+(4*u+b*R)*R-x*R**2)*p-R**3*h*p.diff(u)/4
  G=[16*R*u*(4*u-f(.690)*R),16*R*u*(f(.715)*R-4*u),64*u**2*(f(.972)*R-4*u),64*R*u**2*(f(.2591)*R+4*u-f(.93)*hc)][j]
  pol=S.Poly(G-(R*H.diff(u)+2*H)*ha**2*(hc if j==3 else 1),u)
  c=min([p.subs(u,0),-H.subs(u,0)]+[sum(pol.nth(k)*Q(comb(i,k),comb(32,k)) for k in range(i+1)) for i in range(33)])
  print('weight',j,float(c))
  assert c>f(.000178)
clock()

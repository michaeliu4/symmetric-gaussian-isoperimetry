
from math import comb
import sympy as S
from sympy import Rational as Q
def f(x):return Q(str(x))
def clock():
 u=S.Symbol('u')
 R=1-u
 ptab=[[172363,717209,3446103,7191594422,-15492352176,20845357082,-24717215730,22744714550,-15258014828,4681570904],[356745,1405148,6848018,-7452274178,14817493254,-20178226046,26024373325,-26724808460,21451005999,-9483622448],[161070,634421,3091862,11314141,-20431056281,18471159706,-28362712613,24812538713,-17212845200,2919195919]]
 for j,v in enumerate(ptab):
  a,x,b=map(f,[.3329,.30074,.341] if j==0 else [.2755,.3329,.3176])
  h=R+4*x*u; ha=R+4*a*u
  p=sum(Q(c,10**9)*u**k for k,c in enumerate(v))
  H=(4*u*h+(4*u+b*R)*R-x*R**2)*p-R**3*h*p.diff(u)/4
  G=[16*R*u*(4*u-f(.673)*R),16*R*u*(f(.701)*R-4*u),64*u**2*(f(.96)*R-4*u)][j]
  pol=S.Poly(G-(R*H.diff(u)+2*H)*ha**2,u)
  c=min([p.subs(u,0),-H.subs(u,0)]+[sum(pol.nth(k)*Q(comb(i,k),comb(32,k)) for k in range(i+1)) for i in range(33)])
  print('weight',j,float(c))
  assert c>f(.00016)
clock()

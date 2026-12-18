# T156. Exact V126 low-angle continuation, relative to R205/V126.
from math import comb
from fractions import Fraction as Q
import sympy as sp
def q(x): return Q(str(x))
def qs(*x): return tuple(map(q,x))
def ber(ls,a,b):
 d=len(ls)-1
 aa=[sum(ls[j]*comb(j,k)*a**(j-k) for j in range(k,d+1)) for k in range(d+1)]
 if b is None:return aa
 return [sum(aa[j]*(b-a)**j*Q(comb(i,j),comb(d,j)) for j in range(i+1)) for i in range(d+1)]
def root(a,dr):
 if a is None:return None
 L=int(float(a)**.25*10**7)
 h=Q(L,10**7);H=h+Q(1,10**7)
 assert h**4<=a<=H**4
 return (h,H)[dr]
T,Z=sp.symbols("T Z")
def test(l,r):
 l=q(l)
 if r:r=q(r)
 s=T**4;v=q(.0228);delta=s*s-1+v*s
 beta=(Z-q(.15))/q(.78)
 w=beta**2*(q(1.18)-q(.18)*beta)
 fL=q(.57)*s-q(.08875);fH=q(.67)*s+q(.32)
 t=q(2.5) if l>=q(2.5) else s;E=t-q(.075)*t*t
 hL=q(.89);hH=T**3*(q(1.28)-q(.335)*E)
 rho=q(1.06)*(q(.75)*q(.89))**2/q(1.655)
 p=(q(.57)**2+q(.0065))/q(1.845)
 t0,U=qs(1.15,1.090518) if l<q(2.1) else qs(1.32,1.187835)
 assert U**50>t0**31
 PL=((1-q(.89)**2+rho-q(.0069854)-p)*U*(q(.38)+q(.62)*T/t0)+p*s*s)*T**6-rho
 PH=(q(.67)**2*s*s+q(.335)**2*s*E)*T**6
 h=w*hL+(1-w)*hH;P=w*PL+(1-w)*PH;f=w*fL+(1-w)*fH
 t=s-q(1.7)
 if l<q(2.1):
  Y=q(1.16275)-q(.138)*q(.33)+q(1.18)*t-q(.75)*t*t
  A0=q(.005); gain=0
  H=q(.135)*q(.102)**2
  d=1-v*s
 else:
  Y=q(1.54);A0=q(.005);gain=0;H=q(.135)*q(.102)**2
  d=q(.934) if l<q(2.875) else q(.56875)
 debit=q(.95)*q(.0006)*s**3+(s*s if l>=q(15.5) else 0)
 costs=q(.003)*(1+s)*(s-1+v/2)**2+H+(q(.02)*(s-1)**4 if l<3 else q(.11)*s)+(0 if l<q(2.875) else q(.077)*s*(s-q(2.875)))
 A=T**6*d*(Y+(s*s-1)*(f*f-q(.49)**2)+gain-costs-debit-q(2.4)*s**3*(q(.93)-Z)*(v*Z-A0))-h*h*((s*s-1)*d+v*s**3)-P*d*delta
 B=T**6*d*2*(f-q(.51758)*(s*Z+q(.0225)))**2
 L,R=root(l,0),root(r,1)
 aux=sp.Poly(A.subs(Z,q(.93)),T)
 rm=min(ber([Q(a) for a in aux.all_coeffs()[::-1]],L,R))
 assert rm>0,(l,rm)
 pol=sp.Poly(A+B,T,Z)
 M,N=pol.degree(T),pol.degree(Z)
 rows=[ber([Q(pol.nth(i,k)) for i in range(M+1)],L,R) for k in range(N+1)]
 def zz(v0,v1,depth=0):
  g=[min(ber(r,v0,v1)) for r in zip(*rows)]
  h=min([g[0]]+[y for y in g if y or R])
  if h>0:return depth,h
  assert depth<10,(l,v0,v1,float(h))
  v=(v0+v1)/2
  i,a=zz(v0,v,depth+1);k,b1=zz(v,v1,depth+1)
  return max(i,k),min(a,b1)
 dist,amin=zz(q(.15),q(.93));print(l,M,N,dist,float(rm),float(amin))
for l,r in [(1.70,2.10),(2.1,2.5),(2.5,2.875),(2.875,3),(3,None),(15.5,None)]:test(l,r)
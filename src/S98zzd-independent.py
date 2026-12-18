"""Coordinator rational replay of S98zzd's final and intermediate scalar inequalities."""
from fractions import Fraction as Q
from math import isqrt,factorial
from itertools import product
S=10**16
def sl(v):
    v=Q(v);return Q(isqrt(v.numerator*S*S//v.denominator),S)
def su(v):return sl(v)+Q(1,S)
def e_low(x):
    assert 0<=x<Q('.5')
    return sum((-x)**j/factorial(j) for j in range(12))
def Qs(s):return tuple(map(Q,s.split()))
def P(a,b=0,c=0):return (Q(a),Q(b),Q(c))
def add(p,q):return tuple(x+y for x,y in zip(p,q))
def mul(p,t):return tuple(x*t for x in p)
def at(p,r):return p[0]+r*(p[1]+r*p[2])
def mn(p):return min(p[0],sum(p), at(p,-p[1]/(2*p[2])) if p[2]>0 and 0<-p[1]<2*p[2] else p[0])
def mx(p):return -mn(mul(p,-1))
# b0,p,B,mu,lam,g,l0,c2,c3,c1,f,V,shift,y0,i,delta,fs,beta
R=[
'.20 .204 .0286 .315 1.14 .489 .990 1.166 .303 .283 1.147 4.1 2.55 .660 4.35 .301 .111 .152',
'.204 .22 .0286 .315 1.14 .489 1.012 1.127 .327 .316 1.105 4.1 2.55 .643 4.67 .312 .109 .148',
'.22 .238 .0288 .407 1.213 .482 1.385 .960 .447 0 .919 4.4 3.35 .585 5.79 .363 .106 .143']
alpha,beta,c=Qs('.096 .518 1.046')
# Lower bound for the cubic in the symmetric product argument.
def ss(v):return alpha*beta*(c+v-Q('.08'))**2-(c*v-v*v)*(c*(alpha+beta-v)-alpha*beta)
def deriv(v):
 return 2*alpha*beta*(c+v-Q('.08'))-(c-2*v)*(c*(alpha+beta-v)-alpha*beta)+c*(c*v-v*v)
assert 2*alpha*beta+2*(c*(alpha+beta-alpha)-alpha*beta)+2*c*(c-2*beta)>0
v=Q('.18')
assert ss(v)>Q('.00229') and -Q('.00029')<deriv(v)<0
assert ss(v)+deriv(v)*(beta-v)>0
assert (1+1/Q('.06'))/(Q('.9714')*Q('1.008'))**2<Q('18.5')
assert Q('.518')*(Q('.33')/Q('.67'))/4<Q('.093')
for id,s in enumerate(R,1):
 b,p,B,mu,lam,g,l0,c2,c3,c1,f,V,c,y,I,d,fs,be=Qs(s)
 lohi=[Q(0),Q('.222')] if c1 else [Q(0)]
 assert mn(P(c2,-c3,'1.228'))>=f
 assert d<=1-Q('.913')*p*p-y and be>Q('.101')
 if c1:
  Lmax=[Q('1.211'),Q('1.232')][id-1]
  assert Lmax>1/((1-Q('.85')*p)*(1-B*B))
  assert Lmax<l0+Q('.222') and V>Q('18.5')*(Lmax-l0)
 else:Lmax=l0
 assert lam>=su(Lmax/(1-p*p))
 assert g<1/(2+max(Q('.0436') if c1 else Q('.071'),0))
 a=Q('.138')
 beta=sl(Q('3.14159265'))/8*e_low(2*p/sl(Q('3.14159265')))/(1+4*p/(3*sl(Q('3.14159265'))))
 fl=e_low(Q('1.33')*p-Q('3.323')*a/(3*(1+Q('.75')*a*6/Q('3.323'))))/(6*(1+Q('.75')*a*Q('1.33'))**2)
 assert fs<fl and be<beta
 sp=sl(Q('3.14159265'));cp=15*sp*e_low(Q('1.806')*p)/(144*(1+Q('.75')*Q('1.806')*p)**4)
 cn=3*su(Q('3.14159266'))/(16*Q('1.14')**2*sl(Q('1.14')))
 assert (cn-cp)/2<Q('.101')
 K=Q('.98')*(c-1)**2
 def J(w):return 1+B*((2*c-2)*(l0+w)+2*c*(V-Q('18.5')*w))+g*(p*p*(l0+w)-b*b*(V-Q('18.5')*w))
 G0=c*c*g-J(0)/f
 Gp=-(J(1)-J(0))/f-J(0)*c1/(f*f)
 d0=69*b*b*y*y+b*b*y-1
 dd=138*b*b*y+b*b; k0=1/dd
 den=K*(y-g-k0*d0)
 assert G0*d0-K*(y-g)>Q('.00035') and G0*dd>K and den>0
 assert (G0-K*k0)/den>I
 if c1:assert Gp/den>Q('5.8')
 Tmax=1/(I*(f-Q('.222')*c1));m=Q('.951') if c1 else Q('.923')
 assert Tmax<Q('.214')
 assert y*((B+p*p*(Lmax+Q('2.46'))*Tmax)/(1+m)+p*p*Lmax*Tmax/(1+Q('.98')))<Q('.027')
 t=Q('.37')
 for w in lohi:
  ell=l0+w;H=P(ell,lam)
  Z=P(Q('2.198')+Q('.82')*p*ell,Q('.82')*p*lam,-Q('2.198'))
  C=P(c2-c1*w,-c3,'1.228')
  t0=Q('.418')
  Cx=mul(add(P(1-B*ell-p*p*ell/(t0*(2-Q('1.25')*p)), -p*mu*lam),mul(Z,-t0/2)),Q('6.4')*t0)
  Cx=add(Cx,P(b*b*ell))
  assert mn(add(Cx,mul(C,-1)))>=0
  A=add(mul(Z,t/2),P(p*p*ell/(4*t*(2-Q('1.25')*p))-b*b*ell/(Q('6.4')*t),p*mu*lam/2))
  assert mx(A)<Q('.47')
  for nu in [Q(0),Q('.23')]:
   k=I+Q('5.8')*w
   L=d*((1-p*p)*fs+b*(be-Q('.101')*d))-Q('.173')*p*Q('.027')-fs*(1-nu)/(k*(1-B)*Q('6.4')*t)
   Pn=add(P(fs*nu+p*Q('.183')*ell),add(mul(A,fs*(1-nu)/(1-B)),mul(H,p*Q('.173'))))
   result=add(mul(C,L),mul(Pn,-1/k))
   assert result[2]>0 and mn(result)>Q('.00140')
   print(id,float(w),float(nu),float(mn(result)))

from fractions import Fraction as F
from math import isqrt
def f(x):return F(str(x))
P=f(.262); l=f(.2591)
def up3(z):
 j=0; k=20000
 while k-j>1:
  t=(j+k)//2
  if F(t,10000)**3>z:k=t
  else:j=t
 return F(k,10000)
def up2(z):return F(isqrt(int(z*10**8))+1,10000)
def ceil(z):return F(int(z*10000)+1,10000)
def floor(z):return F(int(z*10000),10000)
def boot(lo,hi):
 lo,hi=map(f,(lo,hi))
 L=f(1.8);T=f(1.03);c=f(1.90);g=f(.39);B=P*P*hi
 A=f(.33);o=f(3.2);C=f(1.915)/(4*o*A);h=P*(f(.732)+f(.075)*f(1.1))/(4*o*A)
 assert A/(1-C)<f(.604)
 for i in range(10):
  g=max(g,floor(1/(2+(B+L*P**2)/(1-P*c))))
  L=min(L,ceil(T/(1-P*c)),ceil((1+c)*f(1.0151)/(f(1.0151)+l*f(.244)*c)*(f(.9854)-lo)))
  D=min(f(.345)+B,2*hi-1+B-l**2*hi*(2*hi-L)) if 2*hi>L else f(.345)+B
  mu=min(1,ceil(up3((P*(T+hi))**2)/(1-B-P*P*L)))
  j=ceil((h+P*P*A*(2*o/f(1.6725)-1)+B*(1-C/2)+(h+mu*P+C*B)**2/(4*C*(1-B/2)))/(1-C))
  T=ceil(f(.604)*D+j*L);c=ceil(P*hi+up2(T/g))
  print(i,float(g),float(L),float(D),float(mu),float(j),float(T),float(c))

 return L,mu
assert all(x<y for x,y in zip(boot(.53,.68),map(f,(.58,.48))))
assert all(x<y for x,y in zip(boot(.68,.9854),map(f,(.65,.6))))

import sympy as S
from math import comb
p=lambda a:S.Rational(str(a))
b,B,L,z=S.symbols('b B L z')
P=p(.262); l=p(.2591); M=p(1.04); z0=p(.947);d0=p(.975)
q0=p(4.9)*P**2/(2*(2-p(1.25)*P))
om=P*(p(.732)+p(.075)*p(1.9))/p(4.9)
def poltest(poly,var,iv):
 A=S.Poly(poly,*var);ar=dict(A.terms());deg=A.degree_list()
 for i,(n,(lo,hi)) in enumerate(zip(deg,iv)):
  # normalized Bernstein coefficients of t^j
  T=[[sum(comb(j,h)*lo**(j-h)*(hi-lo)**h*S.Rational(comb(k,h),comb(n,h)) for h in range(min(j,k)+1)) for k in range(n+1)] for j in range(n+1)]
  nr={}
  for po,v in ar.items():
   for k,t in enumerate(T[po[i]]):
    u=(*po[:i],k,*po[i+1:]);nr[u]=nr.get(u,0)+t*v
  ar=nr
 return min(ar.values())
def aver(h,band):
 C,A,J,I,D,F,E=h; y0,y1,M1,L1,mu1,target=band
 Q=1-B-b*b*L;v0=1-z0-B;c=d0+M*v0;de=1-B/2
 ar=[]
 for U in [0,L/2]:
  ct=C+A*(Q-1)+J*v0-I*c+F*(v0**2+b*b*U)+E*(b*b*L+(Q-1)*v0)
  al=I+D*(M*de*(1+b*b*U)-2*(c+M*b*b*U))
  for mu in [p(.145),mu1]:
   ga=2*om+b*mu
   H=p(4.9)*(M1-1+B-b*b*L)/36+(q0+om)*L+(om+b*mu)**2*(L-2*U)/4
   K=D*M*(4*de*Q-2*b*b*H-de*(1+b*b*U)*ga*ga/4)
   hs=ct+D*(Q+c*c+M*M*b*b*U-M*de*(1+b*b*U)*ga/4)-al*ga/4-target
   box=[(l,P),(l*l*y0,P*P*y1),(0,L1)]
   ar.append(poltest(-al*K-hs**2,[b,B,L],box))
 print('aver',*[float(t) for t in ar])
 assert min(ar)>0
def cover(h):
 C,A,J,I,D,F,E=h;b0=(z-p(.25))/p(.71); r=b0**2*(1+(p(.18)+p(.4)*b0+p(.3)*b0**4)*(1-b0))
 lo=[(p(.39),p(.22)-p(.12)/p(.70)),(p(.27),p(.22)),(p(.27)-p(.35)*p(1.015),p(.57)),(p(.27)-p(.35)*p(1.015)-p(.08)*p(1.18),p(.65))]
 hi=[(p(.39),p(.67)),(p(.39)-p(.065)*p(1.18),p(.735))]
 def pos(t,a,c,deep=0):
  v=poltest(t,[z],[(a,c)])
  if v>0:return float(v),deep
  assert deep<18,(float(a),float(c),float(v))
  mid=(a+c)/2; P=pos(t,a,mid,deep+1);Q=pos(t,mid,c,deep+1)
  return min(P[0],Q[0]),max(P[1],Q[1])
 ar=[]
 for a,c,R in [(0,p(.25),0),(p(.25),p(.96),r),(p(.96),p(1.18),1)]:
  for u,j in (lo[:1] if R==0 else lo):
   for v,k in (hi[:1] if R==1 else hi):
    g=M*z0-d0;t=1-M*z
    a0=C-A-J*z0+I*g+D*g**2+F*z0**2+E*z0-R*u-(1-R)*v
    a1=J*z+I*t+2*D*g*t-2*F*z0*z-E*z-R*j-(1-R)*k
    a2=A+D*t*t+F*z*z-E*z0; a3=E*z
    neg=a2**2*(4*a2*a0-a1**2)+a3*(4*a1**3-18*a2*a1*a0+27*a3*a0**2)
    ar += [pos(a0,a,c),pos(neg,a,c)]
 print('cover',min(t[0] for t in ar),max(t[1] for t in ar))
 assert A>E*z0 and F>=0 and D>0 and E>=0
rows=[
 ([.52484,.33357,-.33371,.11669,2.9168,.10259,.07888],[.53,.68,1.33,.58,.48,.515]),
 ([.52492,.35409,-.37379,.07328,3.02355,.12714,.05528],[.68,.9854,1.345,.65,.6,.515]),
 ([.51539,.32562,-.31655,.08695,4.26796,0,.18269],[.72,.82,1.31,.21,.48,.509]),
 ([.51576,.32437,-.31114,.08981,4.21377,0,.16831],[.72,.82,1.285,.25,.48,.509])]
for v,d in rows:
 h=list(map(p,v));band=list(map(p,d))
 print(v,d)
 cover(h);aver(h,band)
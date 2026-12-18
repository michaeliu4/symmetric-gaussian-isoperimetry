import sympy as S
from sympy import Rational as R,Poly
from math import comb,lcm
import numpy as np
b,x,t=S.symbols('b x t')
def bintrans(n,l,r):
 l=R(l)
 if r==None:r1=R(1)
 else:r1=R(r)-l
 m=lcm(l.q,r1.q)
 h=lcm(*(comb(n,i) for i in range(n+1)))
 mat=np.empty((n+1,n+1),object)
 for j in range(n+1):
  for i in range(n+1):
   m0=int(l*m);m1=int(r1*m)
   mat[j,i]=sum(comb(i,k)*m0**(i-k)*m1**k*m**(n-i)*comb(j,k)*(h//comb(n,k)) for k in range(min(j,i)+1)) if r!=None else (comb(i,j)*m0**(i-j)*m**(n-i+j)*h if i>=j else 0)
 return mat,h*m**n
def bounds(poly,vars,degs,steps):
 p=Poly(poly,*vars).clear_denoms(convert=True)
 a=np.zeros(tuple(1+i for i in degs),dtype=object)
 for e,v in p[1].terms():a[e]=int(v)
 for i,(n,s) in enumerate(zip(degs,steps)):
  M,k=bintrans(n,*s); a=np.moveaxis(np.tensordot(M,a,axes=(1,i)),0,i)
  if not i:div=int(p[0])
  div*=int(k)
 return a.min()/div



P=1-t*t
u=(t-R('.55'))/R('.244')
g=R('.46')*u**2+R('.71')*u**5
k=R('.853')
rho=R('.28')
T=t*g
D=1-T+P*g.diff(t)
tB=t+g*P
F=S.cancel(4*(D+2*t*tB)*(2*P*tB-k*t)-t*P*(4*tB+rho*g)**2)
J=S.cancel(4*(2*P-k*t*t)*(12*P+2*t*t)-t*t*P*R('4.28')**2)
L=['.55','.675','.794']
for y in [S.cancel((t*g.diff(t)-12*g)/(t-R('.55'))),F,J,R('.50')*(t**3-R('.14'))**2-R('.233')*t**2*P*g]:
 n=Poly(y,t).degree()
 print(n,[bounds(y,[t],[n],[(l,r)]) for l,r in zip(L,L[1:])])

k=R('.853');d=R('.0065');m=R('.905')*R('.75');a=R('.905');j=R('.57');l=R('1.0015');r=R('.794');c=R('.22');A=R('1.06');b=R('.065')
for D in [R('-.01'),R('.002')]:
 for y,L in [(c,[1,l]),(j,[l,'1.04','1.08','1.15',None])]:
  p=(1-a*a)*t**2+A*m**2/R('1.7')*(t*t-t**-15)+(y*y+d)/R('1.8')*(t**20-t*t)-(y*y-c*c)/R('1.8')*t**2*(l**18-1)
  theta=p/t**20+D/t**20-R('.0185');dr=t*theta.diff(t)/10
  V=k*theta-R('.80')*p/t**20-D/t**20+d
  E=(A*b*r*t**10-R('.06'))*m*m*t**-35/R('.74')
  for F in [R('.233')-theta,dr+R('.28')*theta,R('3.2')*theta-dr,V,V-E]:
   print(float(D),float(y),[bounds(S.cancel(t**35*F),[t],[35],[(l0,r0)]) for l0,r0 in zip(L,L[1:])])

from math import factorial
v=t**2
g=1+R('.0368')*v*v*(2+R('1.36')*v)+R('.0368')**2*v**4
f=1-R('.0665')*v**2+R('.00175')*v**4
L=[0,1,'1.5',2,'2.5',3,4]
F=S.expand(1-f**2*g)/t**4
F=S.cancel(F.subs(t,S.sqrt(x)))
print('poly', [bounds(F,[x],[10],[(c,d)]) for c,d in zip(L,L[1:])])
for deg in [5]:
 P=Poly(S.expand(t**4*(1-v/4)**2*f*sum((-x*v/2)**i/factorial(i) for i in range(deg+1))),t)
 M=R('1.12')*R('.998')*sum(v*R(2)**(i+1)/(i+1) for (i,),v in P.terms())
 for w in ['.26','.34']:
  for l,r in [('.3117','.675'),('.257','.312')]:
   Y=x*x*(M-R(w))
   print(deg,w,l,r,bounds(Y,[x],[deg+2],[(l,r)]))

for seg in ((0,1),(1,'1.5'),('1.5',2)):
 print(bounds(2+R('1.36')*t*t-(1+R('.4')*t)**2*(1+R('.636')*t),[t],[3],[seg]))
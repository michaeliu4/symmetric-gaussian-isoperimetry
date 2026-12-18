import sympy as S
from sympy import Rational as R,Poly
from math import comb,lcm
import numpy as np
b,x,t=S.symbols('b x t')
from functools import cache
@cache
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




u=S.Symbol('u')
p=1+t*t;v=t*t/p
h=R('1.389');k=R('.311993146')
for l,r,d in [('0','.2','0'),('.2','.4','-.12'),('.4','.8','-.25')]:
 h=h.subs(t,R(l))+R(d)*(t-R(l)) if hasattr(h,'subs') else h+R(d)*(t-R(l))
 k=k.subs(t,R(l))-R(d)**2*(t-R(l))*(1+R('.0445')*(t+R(l)))
 P=R('.1225')*t+R('.3185')-k
 H=h*h-R('.455')**2-t*k;U=(1-t*t)*H+4
 D=p*U**2-32
 A=R('1.1')/p**2*(-R('.5')+R('.77')*v)+R('.05')*v**3/p**2
 B=(1-v)*(R('.708')-R('.19')*t*t-R('1.5'))+R('.10')+R('.6')*v**4
 M=R('1.022')*t*h**2+P
 J=16*(-A)*(-4*B)-M**2
 for poly in [D,p**9*J]:
  q=S.cancel(poly)
  z=bounds(q,[t],[S.degree(q,t)],[(l,r)])
  assert z>0
  print(l,r,S.degree(q,t),float(z))

Z=R('.0074');yy=R('.19')
m=list(map(R,['.20','.20','.30','.50','.65','.65','.60']))
j=list(map(R,['.019','.04','.08','.15','0']))
r=S.Symbol('r')
e=4*Z**2*sum(z*r**(4-i) for i,z in enumerate(j))+4*Z**4*sum(z*r**(6-i) for i,z in enumerate(m))
r0=R('2.55')
tt=R('.35')/Z
lin=e.subs(r,r0)+S.diff(e,r).subs(r,r0)*(r-r0)
Q=S.expand(lin+(r-r0)**2*(e-lin).subs(r,tt)/(tt-r0)**2)
print(Q.evalf(15))
Q=S.Poly(Q,r)
J1,K1,L1=map(R,['.02458','-.12476','.15888'])
assert all(a>=z for a,z in zip([J1,K1,L1],Q.all_coeffs()))
p=1+t**2;d=t-1; Fl=1-d/2;Fu=Fl+d**2/8+d**3/16
for l,u,v in [('.8','1','-.25'),('1','1.03','-.8'),('1.03','1.20','-.4')]:
 v=R(v);a=R(l) if R(l)>1 else R(1)
 I=lambda s: s+R('.0445')*s*s
 h=R('1.215')-R('.8')*(a-1)+v*(t-a)
 k=R('.2692')-R('.64')*(I(a)-I(1))-v**2*(I(t)-I(a))
 P=R('.1225')*t+R('.3185')-k;H=h*h-R('.455')**2-t*k
 D=(1-t*t)*H-4*(Fu-1)
 A=Fl*(3*t**4/p**2-10*t**6/(3*p**3))-J1-Z**2*R('1.015')/R('.97')*t**4*h**2
 B=4*t**3*(1-Fl)/p**2+t**2*(R('1.015')*t*h**2+P)+K1
 D1=R('.307')-L1+D/Z**2+(6-2*Fu)/p-yy
 for poly in [A*p**3,(4*A*D1-B*B)*p**4]:
  q=S.cancel(poly)
  z=bounds(q,[t],[S.degree(q,t)],[(l,u)])
  assert z>0
  print(l,u,S.degree(q,t),float(z))

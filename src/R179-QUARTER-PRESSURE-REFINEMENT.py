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
 
 
 return R(int(a.min()),div)
def q(v):return R(str(v))
p=q(.25);g=q(.483);a=q(.40);c=q(2.198)/(q(12.8)*a)
def hh(y):return p*(1-q(.786)*p*y)**2/(q(12.8)*a)
def cc(y):return q(.13021)+q(.03512)*y
for y in (q(.5),q(1)):
 B=p*p*y
 J=hh(y)+p*p*(y+q(6.4)*a/q(1.6875)-a)-c*B/2+(hh(y)+p*q(.396)+c*B)**2/(4*c*(1-B/2))
 print(float(J),float(cc(y)))
 assert cc(y)>J
y=x
pts=list(map(q,[.67,.69,.70,.712,.72,.74,.76,.77,.78,.80,.84,.89,.935,.965,1]))
ranks=[q(1.381),q(1.369)-q(.5)*(y-q(.8)),q(1.318)-q(1.45)*(y-q(.85)),q(1.23)-q(2.18)*(y-q(.9)),q(1.105)-q(2.95)*(y-q(.95))]
stars=[(1.385,.460),(1.340,.458),(1.30,.455),(1.20,.447),(1.1,.432),(1.00,.410)]
mn=[S.Integer(2)]*(2+len(ranks)+2*len(stars))
for i,(lt,Tt) in enumerate(stars):
 den=1-c-q(lt)*cc(q(.67)); m=q(Tt)*den-a*(q(.34)+q(.67)*p*p)
 print(lt,Tt,float(den),float(m));assert den>0 and m>0
for lft,rgt in ((pts[:10],.8),(pts[9:],1)):
 w=q(1.33)-q(1.08)*y if rgt==.8 else q(2.375)*(1-y)
 E0=1-y-q(.118)*b*b
 e=(1/g+b)*(1-w)**2;eps=(1+b*y)*(y/g-1)*w*w;D=1+2*w*(y/g-1)+w*w*(1-(2+b*y)*y/g)
 C1=(1+g*b)**2;J1=C1*D+e*(y-g)*(2+b*(g+y));K=C1-q(1.235)*b*b*J1
 def keep(idx,poly):
  p0=Poly(poly,b,y)
  for lo,hi in zip(lft,lft[1:]):
   z=bounds(p0,[b,y],[10,10],[(q(.22),q(.25)),(lo,hi)])
   mn[idx]=min(mn[idx],z)
 keep(0,J1);keep(1,K)
 for om in (q(.597),q(.76)):
  F=C1*(eps*(1-b*b*y)+e*(1+b/om)*E0)
  Q=C1*(D*b*b-b*e/om)+J1*b*b*(q(2.855)-q(1.235)*b*b)
  for i,d0 in enumerate(ranks):
   for L in (0,q(2.109)*E0):
    keep(i+2,(d0-1+b*b*y)*K-F-Q*L)
  for i,(lt,Tt) in enumerate(stars):
   j=2+len(ranks)+2*i
   for l in (0,q(lt),q(2.109)*E0/q(Tt)):
    M=(1-c)*K-l*(a*Q+cc(y)*K)
    # for each interval choose one of the two valid upper bounds for l
    for lo,hi in zip(lft,lft[1:]):
     if l!=0:
      useE=lo>=q([.69,.70,.712,.74,.77,.80][i])
      if (l==q(lt))==useE: continue
     for ii,pol in enumerate([M,M*q(Tt)-a*F]):
      z=bounds(pol,[b,y],[10,10],[(q(.22),q(.25)),(lo,hi)])
      mn[j+ii]=min(mn[j+ii],z)
print('min',list(map(float,mn)))
assert min(mn)>0
r=x*x
m=q(.799)+q(1.033)*x
N=(q(4)/3*(q(.460)-r)+p*(q(.6371)+q(.825)*x))/q(1.6875)
v=m*m/2
Y=N+(q(1.11)*q(1.221)**2+(1+1/q(.11))*p*p*N*v/q(.911))/q(.9088)**2
for lo,hi in zip([0,q(.2),q(.4)],[q(.2),q(.4),q(.68)]):
 t=bounds(q(2.67)-Y,[x],[8],[(lo,hi)]);print(float(t));assert t>0
z=p*(q(.5341)*(1-r/q(.92))*(q(.5831)+p*q(.5745)*m)+q(.9387))
for lo,hi in [(0,q(.25)),(q(.25),q(.68))]:
 t=bounds(q(.33)-z,[x],[4],[(lo,hi)]); print(float(t));assert t>0

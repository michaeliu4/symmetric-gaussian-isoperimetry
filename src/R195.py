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
 assert all(i<=j for i,j in zip(p[1].degree_list(),degs))
 a=np.zeros(tuple(1+i for i in degs),dtype=object)
 for e,v in p[1].terms():a[e]=int(v)
 for i,(n,s) in enumerate(zip(degs,steps)):
  M,k=bintrans(n,*s); a=np.moveaxis(np.tensordot(M,a,axes=(1,i)),0,i)
  if not i:div=int(p[0])
  div*=int(k)
 
 
 return R(int(a.min()),div)
def q(v):return R(str(v))

from math import isqrt
def up(x):
 return R(isqrt(int(x*10**16))+1,10**8)
print("k16")
rows=[
 [.64,.69,.768,-2.75,.39,5.5,.87,.15,.0028,1.284],
 [.69,.71,.65,-2.4,.595,5.37,.86,.16,.0029,1.294],
 [.71,.73,.606,-2.30,.689,4.38,.85,.162,.00265,1.299],
 [.73,.75,.559,-1.88,.772,4.15,.84,.175,.00285,1.302],
 [.75,.77,.522,-1.60,.848,4.04,.827,.184,.00310,1.302],
 [.77,.79,.490,-1.71,.938,4.20,.811,.182,.00286,1.302],
 [.79,.805,.462,-1.91,1.03,4.31,.80,.179,.00261,1.298],
 [.805,.84,.438,-2.10,1.114,5.15,.785,.174,.00260,1.294],
]
p=q(.254)

i=q(.14); u=q(.34); U=1+u; xi=q(.095); v=q(.155)
factor=2*(1+xi)/q(1.6825)
lm=(U+q(1.915)*factor*(U+i))/(1-q(1.915)*factor*p*p/(4*v))
base=U+i+lm*p*p/(4*v)
bj=base*factor
alpha=lm/(4*(q(3.2)*bj-2*U))
for row in rows:
 lo,hi,w0,w1,g0,g1,t0,K,r,d0=map(q,row)
 Bm=q(.25)**2*lo; Bp=p**2*hi
 dJ=2-U*Bp
 Lmax=q(.87)*q(.88)*(q(.318)+Bp)
 Xmax=Bp+p**2*Lmax
 g=(1+q(.213)*p**2)/(2+Xmax)
 assert q(.488)<g<q(.5) and dJ>q(1.9112) and Xmax<q(.078) and (1-Xmax)/(2+Xmax)**2>q(.213) and t0<2*g and g<t0<q(.878) and dJ*q(.644)>q(1.23)
 y=x
 w=w0+w1*(y-lo)
 emin=g0+g1*(y-lo)
 def check(z):
  return bounds(z,[b,x],[8,8],[(q(.25),p),(lo,hi)])
 e=(1/g+b)*(1-w)**2
 ep=(1+b*y)*(y/g-1)*w*w
 D=1+2*w*(y/g-1)+w*w*(1-(2+b*y)*y/g)
 def H(t,s):
  return ((s*emin-D)*(1+b*t)**2-e*(y-t)*(2+b*(y+t)))
 c1=check(H(g,1+4*K/dJ))
 c2=check(H(t0,1))
 f=r-K*K*(t0-t)**2/(t0-g)**2*(t*((2+Xmax)*t-1)+(1-2*t)**2/q(1.23))
 c3=min(bounds(f,[t],[16],[(g+(t0-g)*j/8,g+(t0-g)*(j+1)/8)]) for j in range(8))
 A=g*K
 nn=q(1.318)/lo**2+p**2
 P=nn*r+q(.75)*p**2*K*K
 E=1+p*p*(q(1.98)-lo)
 C2=E+2*up(E*(nn*A*A+q(.66)*p**2*K*K))
 c0=(up(E-q(.981)**2/(q(1.318)+(p*hi)**2))+up(nn*A*A/4+q(.66)*p**2*K*K))**2
 ct=p*hi*q(1.037)/(d0+(q(.25)*lo)**2)+p*(A+q(.513)*K/17)
 xc=(lm-U)*(1-Bp/2)-base*(1+1/xi)*q(.38)**2
 assert xc>0
 PL=(C2+c0/u+2*p*ct+ct**2/i-U*Bm+lm*(v+Bp)-(lm-U)*Bm/2+bj*q(.222)+((lm-U)*Bp+bj*q(.222))**2/(4*xc))/dJ
 VA=lm*alpha/dJ
 c4=S.Integer(1)
 for om in [q(.680),q(.735)]:
  cap=q(.98614)-y
  for l in [0,Lmax]:
   V=d0-1+b*b*y-b*b*l
   W=(1+b/om)*cap-b*l/om-b*q(.9)*cap**2
   V1=b*b*(VA*V+PL*l)+P/dJ
   gap=d0-(1-b*b*y+ep*(1-b*b*y)+D*b*b*l+e*W+emin*V1)
   c4=min(c4,check(gap))
 print(*map(float,[lo,hi,g,dJ,VA,PL,c1,c2,c3,c4]))
 assert min(c1,c2,c3,c4)>0 and q(1.318)-d0>0
 assert 0<g0<g0+g1*(hi-lo)<q(1.30) and VA<1 and 0<w0+w1*(hi-lo)<w0<1

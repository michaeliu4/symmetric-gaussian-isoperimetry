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

from math import isqrt
def up(x):
 return R(isqrt(int(x*10**16))+1,10**8)
rows=[
 [0.665,0.72,0.73,-2.55,0.47,4.45,0.885,1.33,0,0.17,0.00318],
 [0.72,0.75,0.525,-0.6,0.78,2.25,0.878,1.33,0,0.209,0.00462],
 [0.75,0.78,0.5,-1.1,0.855,3.4,0.877,1.33,0,0.213,0.00478],
 [0.78,0.805,0.472,-1,0.975,5,0.845,1.325,-0.28,0.19,0.0034],
 [0.805,0.84,0.445,-1.88,1.1,5.6,0.8,1.315,-0.49,0.166,0.00215],
 [0.84,0.87,0.382,-1.94,1.29,5.64,0.78,1.291,-0.95,0.162,0.00187],
 [0.87,0.9,0.31,-2.4,1.45,5.64,0.77,1.256,-1.35,0.19,0.00246],
 [0.9,0.98614,0.24,-2.4,1.61,6.9,0.77,1.207,-1.8,0.206,0.00287]]
p=q(.254);g=q(.4876)
for row in rows:
 lo,hi,w0,w1,g0,g1,t0,d0,d1,K,r=map(q,row)
 y=x
 delta=d0+d1*(y-lo)
 w=w0+w1*(y-lo)
 emin=g0+g1*(y-lo)-q(.006) if hi<=q(.805) else g0+g1*(y-lo)
 def check(z):
  return bounds(z,[b,x],[8,8],[(q(.25),p),(lo,hi)])
 e=(1/g+b)*(1-w)**2
 ep=(1+b*y)*(y/g-1)*w*w
 D=1+2*w*(y/g-1)+w*w*(1-(2+b*y)*y/g)
 def H(t,s):
  return ((s*emin-D)*(1+b*t)**2-e*(y-t)*(2+b*(y+t)))
 c1=check(H(g,1+4*K/q(1.9112)))
 c2=check(H(t0,1))
 f=r-K*K*(t0-t)**2/(t0-g)**2*(t*(q(2.078)*t-1)+(1-2*t)**2/q(1.179))
 c3=min(bounds(f,[t],[16],[(g,(g+t0)/2)]),bounds(f,[t],[16],[((g+t0)/2,t0)]))
 A=g*K
 nn=q(1.373)/lo**2+p**2
 P=nn*r+q(.91)*p**2*K*K
 E=1+p*p*(q(2.255)-lo)
 C2=E+2*up(E*(nn*A*A+q(.68)*p**2*K*K))
 c0=(up(E-q(.981)**2/(q(1.373)+(p*hi)**2))+up(nn*A*A/4+q(.68)*p**2*K*K))**2
 ct=p*hi*q(1.037)/(d0+d1*(hi-lo)+(q(.25)*lo)**2)+p*(A+q(.513)*K/17)
 PL=q(2.897)+(C2-q(1.146)+(c0-q(.498))/q(.375)+q(.508)*(ct-q(.270))+(ct*ct-q(.270)**2)/q(.21))/q(1.9112)
 c4=S.Integer(1)
 for om in [q(.63),q(.756)]:
  cap=q(.98614)-y
  for l in [0,q(.405) if hi<=q(.75) else q(1.723)*cap]:
   V=delta-1+b*b*y-b*b*l
   W=(1+b/om)*cap-b*l/om
   V1=b*b*(q(1.243)*V+PL*l)+P/q(1.9112)
   gap=delta-(1-b*b*y+ep*(1-b*b*y)+D*b*b*l+e*W+emin*V1)
   c4=min(c4,check(gap))
 print(*map(float,[lo,hi,P,PL,c1,c2,c3,c4]))


 assert min(c1,c2,c3,c4)>0

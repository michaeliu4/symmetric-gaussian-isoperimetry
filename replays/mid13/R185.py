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

def certify():
 ptab=[
 [27565,16239,458233,726388511,-841751488,852066956,-548169001,-189037074],
 [83054,-7295,1327775,-781466208,861242229,-1201205790,1200874740,-541195728],
 [11174,2480,181834,319817,-2063377320,-863028248,800276570,-7500793530],
 [39724,21637,657830,1498328,1468222410,-1238472030,1470606950,-1702575110]]
 for j,pvals in enumerate(ptab):
  a,x0,b0=map(q,[.229,.143,.254] if j in (0,3) else [.143,.254,.22])
  u=t;r=1-u;h=r+4*x0*u; ha=r+4*a*u; hc=r+4*q(.254)*u
  p=sum(i*u**k for k,i in enumerate(pvals))/S.Integer(10**8)
  H=(4*u*h+(4*u+b0*r)*r-x0*r*r)*p-r**3*h*p.diff(t)/4
  g=[16*r*u*(4*u-q(.680)*r),16*r*u*(q(.735)*r-4*u),64*u*u*(r-4*u),64*r*u*u*(q(.22)*r+4*u-q(.9)*hc)][j]
  poly=g-(r*H.diff(t)+2*H)*ha**2*(hc if j==3 else 1)
  a1,a2,a3=p.subs(t,0),-H.subs(t,0),bounds(poly,[t],[32],[(0,1)])
  print(j,float(a1),float(a2),float(a3))
  assert min(a1,a2,a3)>0
certify()
from math import isqrt
def up(x):
 return R(isqrt(int(x*10**16))+1,10**8)
rows=[[0.655,0.71,0.745,-2.77,0.4157,5.4,0.87,1.31,0,0.154,0.00239],
 [0.71,0.73,0.606,-2.67,0.6688,4.4,0.878,1.312,0,0.197,0.00402],
 [0.73,0.75,0.55,-2.55,0.7613,4.1,0.873,1.314,0,0.22,0.00492],
 [0.75,0.77,0.506,-1.55,0.8357,3.89,0.874,1.314,0,0.217,0.00482],
 [0.77,0.785,0.482,-1,0.9314,3.18,0.872,1.313,0,0.195,0.00385],
 [0.785,0.805,0.466,-1.3,0.9971,3.87,0.868,1.31,0,0.184,0.00338],
 [0.805,0.84,0.44,-1.8,1.0988,5.07,0.835,1.302,0,0.17,0.00253]]
p=q(.246)
for row in rows:
 lo,hi,w0,w1,g0,g1,t0,d0,d1,K,r=map(q,row)
 g=q(.489 if hi<=q(.805) else .4886)
 y=x
 delta=d0+d1*(y-lo)
 w=w0+w1*(y-lo)
 emin=g0+g1*(y-lo)
 def check(z):
  return bounds(z,[b,x],[8,8],[(q(.22),p),(lo,hi)])
 e=(1/g+b)*(1-w)**2
 ep=(1+b*y)*(y/g-1)*w*w
 D=1+2*w*(y/g-1)+w*w*(1-(2+b*y)*y/g)
 def H(t,s):
  return ((s*emin-D)*(1+b*t)**2-e*(y-t)*(2+b*(y+t)))
 c1=check(H(g,1+4*K/q(1.91375)))
 c2=check(H(t0,1))
 f=r-K*K*(t0-t)**2/(t0-g)**2*(t*(q(2.074)*t-1)+(1-2*t)**2/q(1.207))
 c3=min(bounds(f,[t],[16],[(g+(t0-g)*j/8,g+(t0-g)*(j+1)/8)]) for j in range(8))
 A=g*K
 nn=q(1.33)/lo**2+p**2
 P=nn*r+q(1.09)*p**2*K*K
 E=1+p*p*(q(2.4)-lo)
 C2=E+2*up(E*(nn*A*A+q(.695)*p**2*K*K))
 c0=(up(E-q(.981)**2/(q(1.33)+(p*hi)**2))+up(nn*A*A/4+q(.695)*p**2*K*K))**2
 ct=p*hi*q(1.037)/(d0+d1*(hi-lo)+(q(.22)*lo)**2)+p*(A+q(.513)*K/17)
 PL=q(2.855)+(C2-q(1.146)+(c0-q(.502))/q(.38)+q(.5)*(ct-q(.266))+(ct*ct-q(.266)**2)/q(.21))/q(1.91375)
 c4=S.Integer(1)
 for om in [q(.680),q(.735)]:
  cap=1-y-q(.217)*b*b
  for l in [0,q(.342)]:
   V=delta-1+b*b*y-b*b*l
   W=(1+b/om)*cap-b*l/om-b*q(.9)*cap**2
   V1=b*b*(q(1.235)*V+PL*l)+P/q(1.91375)
   gap=delta-(1-b*b*y+ep*(1-b*b*y)+D*b*b*l+e*W+emin*V1)
   c4=min(c4,check(gap))
 print(*map(float,[lo,hi,P,PL,c1,c2,c3,c4]))


 assert min(c1,c2,c3,c4)>0

print("k16")
rows=[[0.655,0.71,0.745,-2.77,0.4217,5.4,0.87,1.31,0,0.154,0.00249],
 [0.71,0.73,0.606,-2.67,0.6748,4.4,0.878,1.316,0,0.197,0.00412],
 [0.73,0.75,0.55,-2.55,0.7673,4.1,0.873,1.318,0,0.22,0.00502],
 [0.75,0.77,0.506,-1.55,0.8417,3.89,0.874,1.318,0,0.217,0.0049],
 [0.77,0.785,0.482,-1,0.9374,3.18,0.872,1.318,0,0.195,0.00395],
 [0.785,0.805,0.466,-1.3,1.0031,3.87,0.868,1.314,0,0.184,0.00348],
 [0.805,0.84,0.44,-1.8,1.1048,5.07,0.835,1.304,0,0.17,0.00263]]
p=q(.254)
for row in rows:
 lo,hi,w0,w1,g0,g1,t0,d0,d1,K,r=map(q,row)
 g=q(.4887 if hi<=q(.805) else .488)
 y=x
 delta=d0+d1*(y-lo)
 w=w0+w1*(y-lo)
 emin=g0+g1*(y-lo)
 def check(z):
  return bounds(z,[b,x],[8,8],[(q(.25),p),(lo,hi)])
 e=(1/g+b)*(1-w)**2
 ep=(1+b*y)*(y/g-1)*w*w
 D=1+2*w*(y/g-1)+w*w*(1-(2+b*y)*y/g)
 def H(t,s):
  return ((s*emin-D)*(1+b*t)**2-e*(y-t)*(2+b*(y+t)))
 c1=check(H(g,1+4*K/q(1.9112)))
 c2=check(H(t0,1))
 f=r-K*K*(t0-t)**2/(t0-g)**2*(t*(q(2.078)*t-1)+(1-2*t)**2/q(1.23))
 c3=min(bounds(f,[t],[16],[(g+(t0-g)*j/8,g+(t0-g)*(j+1)/8)]) for j in range(8))
 A=g*K
 nn=q(1.33)/lo**2+p**2
 P=nn*r+q(.75)*p**2*K*K
 E=1+p*p*(q(1.98)-lo)
 C2=E+2*up(E*(nn*A*A+q(.66)*p**2*K*K))
 c0=(up(E-q(.981)**2/(q(1.33)+(p*hi)**2))+up(nn*A*A/4+q(.66)*p**2*K*K))**2
 ct=p*hi*q(1.037)/(d0+d1*(hi-lo)+(q(.25)*lo)**2)+p*(A+q(.513)*K/17)
 PL=q(2.897)+(C2-q(1.146)+(c0-q(.498))/q(.375)+q(.508)*(ct-q(.270))+(ct*ct-q(.270)**2)/q(.21))/q(1.9112)
 c4=S.Integer(1)
 for om in [q(.680),q(.735)]:
  cap=q(.98614)-y
  for l in [0,q(.342)]:
   V=delta-1+b*b*y-b*b*l
   W=(1+b/om)*cap-b*l/om-b*q(.9)*cap**2
   V1=b*b*(q(1.243)*V+PL*l)+P/q(1.9112)
   gap=delta-(1-b*b*y+ep*(1-b*b*y)+D*b*b*l+e*W+emin*V1)
   c4=min(c4,check(gap))
 print(*map(float,[lo,hi,P,PL,c1,c2,c3,c4]))


 assert min(c1,c2,c3,c4)>0


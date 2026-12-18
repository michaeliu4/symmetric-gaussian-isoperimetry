
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import comb
from fractions import Fraction
from functools import lru_cache
R,b,x,z=ring('b,x,z',QQ)
def n(v): return QQ.convert(Fraction(str(v)))

from math import lcm
import numpy as np
@lru_cache(None)
def bern_mat(m,l,r):
    l=n(l);r=n(r)
    w=lcm(int(l.denominator),int(r.denominator)); L=int(w*l); H=int(w*r)
    c=[comb(m,i) for i in range(m+1)]
    t=lcm(*c); M=np.empty((m+1,m+1),dtype=object)
    v=c[:]
    for i in range(m+1):
        for j in range(m+1): M[j,i]=v[j]*(t//c[j])*w**(m-i)
        v2=[]
        for j in range(m+1):
            v2.append(v[j]*L+(v[j-1]*H-v2[-1] if j else 0))
        v=v2
    return M,t*w**m
def mini(F,m,ran):
    scale=lcm(*(int(a.denominator) for a in F.values()))
    M=np.zeros(tuple(d+1 for d in m),dtype=object)
    for k,a in F.items(): M[k]=int(a*scale)
    for i,d in enumerate(m):
        C,v=bern_mat(d,*ran[i])
        scale*=v
        L=np.moveaxis(M,i,0)
        N=C@L.reshape((d+1,-1))
        M=np.moveaxis(N.reshape(L.shape),0,i)
    return QQ(M.min(),scale)

def base(i,r,l,h,m0,bonus):
 # x here S
 S=x; b0=n(l); b1=n(h); B=n(r)*b1*b1
 H=n(.905); c=n(.22); e=n(.49); J=n(1.0015)
 v=1-S*S
 u0=n(1.401)*b1-n(.0154)
 F0=n(.27)+c*S
 def H0(t):return n(1.28)-n(.14)*t-n(.235)*t*t
 def P0(t):return t*t*(n(.083)+n(.043)*t+n(.054975)*t*t)
 D=n(.00155)-n(.128)*b0+n(.22)*B
 m=n(.76 if i==0 else .765)
 d=n(1.001901 if i==0 else 1.003594)
 left=m0<2
 s=z if left else z**10
 w=s-S
 T=(1+s*S)
 den=S-v*s
 g=S*S+m*w*S+n(.320)*w*w
 rpow=2
 if m0==0:
  g=S**4+m*w*S**3+n(.300)*w*w*S**2-n(.082)*w**3*S-n(.030)*w**4
  rpow=4
 F=n(.27)+c*s
 f=F if m0<3 else F+n(.35)*(s-J**10)
 if left:
  h0=H0(s)**2
  p=P0(s)
  Y=z**0
  MM=s*s
 else:
  Y=z**15
  h0=H*H
  p=(1-H*H)*z**17+n(1.06)*(n(.75)*H)**2/n(1.7)*(z**17-1)+n(.3314)/n(1.8)*(z**35-z**17)-n(.2765)/n(1.8)*z**17*((z if m0==2 else J)**18-1)
  MM=z**0
 # epsilon divided diff uses [−v c (.54+c(s+2S)) S(1+S²) −.2156 B S² + v S .21] / [T (1+S²) S]? v=1-S², real v/S
 # (−v/S c(...)(1+S²)/S−.2156B+v/S*.21)*S²
 ep=-v*c*(n(.54)+c*(s+2*S))*(1+S*S)-n(.2156)*B*S*S+v*S*n(.21)
 # multiply by S (1+S²) Y g den S² ; delta=wT/S
 main=w*T*( ( (d*(S**rpow-g)+(f*f-F0*F0+P0(S)-D*(MM-S*S))*g)*S**2+H0(S)**2*g )*den*Y -S**2*g*(h0*S+p*den))*(1+S*S)
 main+=w*w*ep*S**2*Y*g*den
 p1=((n(.0065)+n(bonus))*(s+1)*w*w+(0 if left else n(.02)*(s-1)**4))
 E=-(v*s*(f**2-F**2)-S*n(.977)*n(r)*b0*b0*(f-F))-S*p1
 # subtract αδw
 if m0!=0:
  if m0==2 and i==1:
   E-=w*T*u0*n(.02)-S*n(.173)*n(.02)**2
  elif m0==4:
   E-=w*T*u0*n(.02 if i==0 else .065)
  else:
   # C² T²/(4lambda) after multiplying by S² vs S; E*S² loses factor S only
   alpha=u0*u0/(4*n(.155 if i==0 else .173))
   E-=w*w*T*T*alpha*n(1.009)
 main+=E*Y*g*den*S**2*(1+S*S)
 if left: main=main.exquo(w**2)
 return main


def check(i,l,h):
 xlo=n(.10 if i==0 else .12)
 xhi=n(.12 if i==0 else .165)
 v0=1-xhi*n(h)/2; v1=1-n(.497)*xlo*n(l)
 rs=[(2,(1.00079,1.0015),.024),(3,(1.0015,1.003),.024),(3,(1.00295,1.0059),.009),(3,(1.0058,1.0106),.002)]
 res=[]
 for j,I,e in rs:
  for k in [.5,1]:
   f=base(i,k,l,h,j,e)
   res.append(float(mini(f,[0,20,180],[(0,1),(v0,v1),I])))
 print(i,l,h,*res,flush=True)
for i in [0,1]:
 for l,h in [(.095,.1),(.085,.095),(.065,.085)]: check(i,l,h)

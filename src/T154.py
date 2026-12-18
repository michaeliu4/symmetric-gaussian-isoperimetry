# T154 check on the central collar. Python 3, sympy and numpy.
from sympy.polys.rings import ring
from sympy import QQ
from math import comb,lcm
from functools import lru_cache
import numpy as np
from fractions import Fraction as Fr
R,i,j,k=ring('i,j,k',QQ)
def q(a):return QQ(Fr(str(a)).numerator,Fr(str(a)).denominator)
@lru_cache(None)
def lift(n):
    d=lcm(*(comb(n,j) for j in range(n+1)))
    return d,np.array([[comb(j,i)*(d//comb(n,i)) for i in range(n+1)] for j in range(n+1)],dtype=object)
def bern(f,dd=None):
    f=R(f)
    assert f
    if dd is None:dd=[max(e[j] for e in f)+1 for j in range(3)]
    mat=np.zeros(dd,object)
    d=lcm(*(int(x.denominator) for x in f.values()))
    for e,c in f.items():mat[e]=int(d*c)
    for h in dd:
        z,n=lift(h-1);d*=z
        mat=np.moveaxis((n@mat.reshape((h,-1))).reshape(mat.shape),0,-1)
    return mat,d
def chk(label,f):
    m,d=bern(f)
    assert m.min()>0
    print(label,m.shape,"%.12g"%(m.min()/d))

def quad(c,b,a):
    dims=[max(e[j] for f in [c,b,a] for e in f)+1 for j in range(3)]
    M,N,P=[bern(f,dims) for f in [c,b,a]]
    l=lcm(M[1],N[1],P[1])
    C,B,A=[t*int(l//d) for t,d in [M,N,P]]
    D=4*C*A-np.minimum(B,0)**2
    assert C.min()>0 and A.min()>0 and D.min()>0
    print("quad",dims,"%.12g"%(D.min()/l**2))
for left in [0,1]:
 for big in [0,1]:
  s=q(.70)*i if left else q(.70)+q(.28866)*i
  v=q(.005)+(q(.0228)-q(.005))*j if left else q(.0228)
  u=q(.006)+q(.596)*k if big else q(.006)*k
  z=q(.93)-u;et=q(.517572)
  g=u*(QQ(7,3)-q(.64)*u/q(.78)**2-q(.18)*u*u/q(.78)**3)
  f=q(.27)+q(.22)*s+left*q(.05)*(1-s/q(.7))
  df=q(.32)+q(.67)*s-f
  h=q(1.28)-q(.155)*s-q(.235)*s*s
  dh=q(.18)*(-s)+q(.260125)*s*s
  dp=s*s*(q(.4489)+q(.112225)*(1-q(.075)*s)-q(.128)-q(.01)*s-q(.0699)*s*s)
  d=s*s-1+v*s
  B=q(.93)*q(.0228)
  chk("sq",f-et*(q(.93)*s+B))
  rr=f+g*df-et*(s*z+B)
  X=g*df*((s*s-1)*(2*f+g*df)+2*B*q(.4874))+2*rr*rr-q(2.4)*s**3*u*(v*z-B)
  X=(X-d*g*dp)*(1-v*s)-d*g*dh*(2*h+g*dh)
  J=(1-v*s)*(g*df*2*q(.4874)-4*et*rr+q(2.4)*s**3*u)
  W=(1-v*s)*2*et**2
  # B=q(.93)*q(.0228)-jj
  quad(X,-J,W)
# d<=0, remaining strip
s=q(.98866)+q(.01134)*i
u=q(.602)*k; z=q(.93)-u; et=q(.517572)
g=u*(QQ(7,3)-q(.64)*u/q(.78)**2-q(.18)*u*u/q(.78)**3)
f=q(.27)+q(.22)*s;df=q(.32)+q(.67)*s-f
B=(1-s*s)*z
chk("sq",f*s-et*z)
rr=(f+g*df-et*s*z)*s-et*B
X=g*df*((s*s-1)*(2*f+g*df)*s+2*B*q(.4874))*s+2*rr*rr
J=(g*df*2*q(.4874)*s-4*et*rr+q(2.4)*s**4*u)
W=i**0*2*et**2
quad(X,-J,W)
b=q(.10)+q(.05)*i
for hi in [0,1,2]:
    x=b+(q(.152)-b)*j if hi==2 else (q(.87)*b+q(.13)*b*j if hi else q(.05)+(q(.87)*b-q(.05))*j)
    v=b*x;w=b*b;s=1-q(.5)*v*k;t=s-1
    f=q(.49)+q(.22)*t
    d=s*s-1+v*s;df=q(.32)+q(.67)*s-f;P=q(1.65)
    C=q(.48766)+v*q(.15)+q(1.14)*w+q(.08)*(x-q(.99)*b)
    E=(d*C-(s*s-1)*(2*f+q(.033)*df)*df-2*q(.4874)*q(.93)*v*df)*QQ(7,3)
    F=2*q(.4874)*df*QQ(7,3)+q(2.4)*s**3
    chk("E",E)
    m=q(.0014)-q(.080)+(q(1.283)+q(1.14)*w)*b+(q(.080)*b+q(1.9)*w-q(.229))*q(.745)*b
    J1=q(.0125)-q(.109)*(x*x+q(.000001))-q(.131)*(q(3.15)*(x*x+q(.000001))+q(2.6)*v+q(2.55)*w)+q(.49)*v-(q(.216)*w+q(.32)*v)/q(1.98)**2+v*(q(.3204)-q(1.14)*v)+2*(q(.907)*w+q(.88)*w**2+q(.080)*(x-q(.99)*b))
    J=d*d*(J1-q(.003))/q(2.012)-q(.0000009)
    if hi==2:J-=m*m*d*d/q(.572)
    h0=q(.93)*v-q(.78)*w
    R0=f-q(.517572)*(q(.93)*s+q(.93)*v)
    K=q(.031)/q(.541)
    A0=(8*P*P*(J+q(.106)*(q(.058)*v)**2)-E**2+8*P*E*R0)*w
    A1=8*P*P*(q(.212)*q(.058)*v*w-q(.028)*v*K)+w*(8*P*(F*R0+E*q(.517572))-2*E*F)
    A2=8*P*P*(q(.106)*w+K)+w*(8*P*F*q(.517572)-F**2)
    chk("A2",A2)
    if hi:
       chk("end",A0+h0*(A1+h0*A2))
       chk("der",A1+2*h0*A2)
       chk("left",A0+8*P*E*q(.038)*h0)
       chk("conc",8*P*F*q(.038)-A2)
    else:
       chk("A0",A0)
       quad(A0,A1,A2)

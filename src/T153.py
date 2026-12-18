# T153 check on the central collar. Python 3, sympy and numpy.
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
for right in [0,1]:
 t=q(.025)+q(.075)*k if right else q(.025)*k
 s=1+t
 rho=q(1.06)*q(.6675)**2/q(1.655)
 B=(q(.0549)+right*q(.2765))/q(1.845)
 A=q(.2079)+rho-B-right*q(.2765)*(q(.025)+q(.845)*q(.025)**2/2)
 p0=A*(1+q(.155)*t-q(.0654875)*t*t)-rho*(1-q(1.5)*t+q(1.875)*t*t)+B*s*s
 H=q(1.28)-q(.335)*s*(1-q(.075)*s)
 h=q(.89)*(1-q(.75)*t+q(.65625)*t*t-q(.6015625)*t**3)
 chk("h",H-h)
 k0=(H-h)*(2*h+q(.033)*(H-h))
 chk("v",q(.15)+q(.84)*t-q(1.026)*s*k0)
 chk("c",(q(.49480)+q(.839)*t if right else q(.48766)+q(1.114)*t)-k0-s*s*(q(.4489)+q(.112225)*(1-q(.075)*s))+p0)
b=q(.10)+q(.05)*i
for hi in [0,1]:
 for right in [0,1]:
    x=b+(q(.152)-b)*j if hi else q(.05)+(b-q(.05))*j
    t=q(.025)+q(.075)*k if right else q(.025)*k
    f=q(.49)+q(.22)*t+q(.35)*right*(t-q(.025))
    s=1+t;v=b*x;w=b*b
    d=s*s-1+v*s;df=q(.32)+q(.67)*s-f;P=q(.517572)*s+q(2.318)*df
    C=(q(.49480)+q(.839)*t if right else q(.48766)+q(1.114)*t)+v*(q(.15)+q(.84)*t)+q(1.14)*w+q(.08)*(x-q(.99)*b)
    E=(d*C-2*(s*s-1)*f*df-2*q(.4874)*q(.93)*v*df)*QQ(7,3)
    F=2*q(.4874)*df*QQ(7,3)+q(2.4)*s**3
    chk("E",E)
    m=q(.0014)-q(.080)+(q(1.283)+q(1.14)*w)*b+(q(.080)*b+q(1.9)*w-q(.229))*q(.745)*b
    J1=q(.0125)-q(.109)*(x*x+q(.000001))-q(.131)*(q(3.15)*(x*x+q(.000001))+q(2.6)*v+q(2.55)*w)+q(.49)*v-(q(.216)*w+q(.32)*v)/q(1.98)**2+v*(q(.3204)-q(1.14)*v)+2*(q(.907)*w+q(.88)*w**2+q(.080)*(x-q(.99)*b))
    J=d*(J1*q(.497)*v+t*q(.0584))-q(.003)*(1+s)*(t+q(.5)*v)**2-q(.0000009)
    if hi:J-=q(.6)*m*d*(x-b)+(q(.4)*m*d)**2/q(.508)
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
       chk("left",A0+8*P*E*q(.039)*h0)
       chk("conc",8*P*F*q(.039)-A2)
    else:
       chk("A0",A0)
       quad(A0,A1,A2)
    for uu,gg,dC in [(q(.014),q(2.29),q(.001)),(q(.04),q(2.22),q(.0031)),(q(.10),q(1.55),q(.015))]:
       M=q(.517572)*s+gg*df
       chk("slope",8*q(.517572)*M-F)
       chk("H",F*(R0+M*uu-uu*F/q(4.140576))-q(.517572)*(E+dC*d*QQ(7,3)))

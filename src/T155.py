# T155 check on the central collar. Python 3, sympy and numpy.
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

for upper in [0,1]:
 for ulo,uhi in [(0,q(.006)),(q(.006),q(.602))]:
    N=(q(5)/6+(q(10)/11-q(5)/6)*i if not upper else q(10)/17+(q(5)/6-q(10)/17)*i)
    w0=1-N
    B=q(.005)+q(.0175)*j
    u=ulo+(uhi-ulo)*k
    z=q(.93)-u
    g=u*(QQ(7,3)-q(.64)*u/q(.78)**2-q(.18)*u*u/q(.78)**3)
    rho=q(1.06)*q(.6675)**2/q(1.655)
    c=q(.3314)/q(1.845)
    A=q(.2079)+rho-c-q(.2765)*(q(.025)+q(.845)*q(.025)**2/2)
    y=A*(1+q(.155)*w0+q(.0895125)*w0**2+q(.064)*w0**3)-rho*(1-q(1.5)*w0+q(.375)*w0**2+q(.0625)*w0**3+q(.0625)*w0**4)
    P=q(.4489)*N+q(.112225)*(N-q(.075))-N**3*(y-q(.027))-c*N
    f=q(.57)-q(.08875)*N
    df=q(.40875)*N+q(.1)
    h=q(.89)*N**2*(1-q(.75)*w0-q(.09375)*w0**2-q(.0390625)*w0**3-q(.1171875)*w0**4)
    H=q(1.28)*N*N-q(.335)*(N-q(.075))
    chk("h",H-h);chk("hh",2*h-H);chk("P",P)
    v=q(.0228)
    d=1-N*N+v*N
    rad=(1-N*N)*((q(.0183) if upper else q(.0323))*w0-q(.00225)*N)
    sq=f+g*df-q(.517572)*(z+B*N)
    X=2*sq**2*N**2-q(.000018)*N**4-q(2.4)*N*u*(z*v-B)+rad*N
    X+=g*df*((1-N*N)*(2*f+g*df)+2*B*q(.4874)*N**3)
    X=(X*N-g*d*P)*(N-v)-g*d*(H-h)*(2*h+g*(H-h))
    chk("poly",X)
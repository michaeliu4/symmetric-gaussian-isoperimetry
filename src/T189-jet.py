# T189 quarter-next test, exact rational 2x2 comparison on a fixed moment section
from sympy.polys.rings import ring
from sympy import QQ
from math import comb
from fractions import Fraction
Rng,r=ring("r",QQ)
def Q(x):
    u=Fraction(str(x))
    return QQ(u.numerator,u.denominator)
def vec(A,B,C):
    return [A,B,C]
def out(v):
    a,b=v
    return [a*a,a*b,b*b]
def plus(A,B):
    return [a+b for a,b in zip(A,B)]
def dif(A,B):
    return [a-b for a,b in zip(A,B)]
def scale(A,c):
    return [a*c for a in A]
def prod(A,v):
    a,b,c=A;x,y=v
    return [a*x+b*y,b*x+c*y]
def inv(A):
    a,b,c=A
    assert a>0 and a*c>b*b
    return scale([c,-b,a],1/(a*c-b*b))
def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]
t=Q(.218); R=Q(.645); h=Q(.114); k=Q(.18)
d=44; nh=(1-t*t-R*R)/(h*h); n0=d-2-nh
N=n0*R*h*h
x=t**3+R**3+nh*h**3
xi=(x-Q(.2582))/(Q(.38)-Q(.2582))
T=xi*(Q(1.35)-Q(.35)*xi)
Tp=(Q(1.35)-Q(.70)*xi)/(Q(.38)-Q(.2582))
z0=Q(.93)+Q(.03)*T
de=Q(.000001)
z=z0-de
a=z/(t+R+nh*h)
be=(z-Q(.25))/(z0-Q(.25))
ramp=Q(.18)+Q(.40)*be+Q(.30)*be**4
u=be**2*(1+(1-be)*ramp)
uz=(2*u/be+be**2*((1-be)*(Q(.40)+Q(1.20)*be**3)-ramp))/(z0-Q(.25))
X=Q(.09)*Tp*be
et=Q(.20)*u*(1-u)*(1-Q(.4)*u**5)
etp=Q(.20)*((1-2*u)*(1-Q(.4)*u**5)-2*u**5*(1-u))
F=-de*(Q(2.4)-(1-T)*(Q(.65)-3*de))
Fz=Q(2.4)+(1-T)*(-Q(.65)+6*de)
Fx=-Q(.09)*Tp*Fz-3*Tp*de*(Q(.65)-3*de)
G=Q(.33)*Q(.73)**2/Q(.55)**3
g=lambda y:G*max(y-k,QQ.zero)**3
gp=lambda y:3*G*max(y-k,QQ.zero)**2
Qstar=R*g(R)
cap=N*R*g(R)/(R-h)**2*(3/(R-k)-2/(R-h))
mu=Q(.04675);sig=Q(.006)
assert 0<cap<Qstar and Q(.171)<a<Q(.172)
print('x,a,M,N,cap',*[float(v) for v in (x,a,d*a*a,N,cap)])
def spec(b,df,s):
    dt=1/(1-b*s*t)
    hh=-Q(.35)*(1-Q(.25)*s)
    fh=Q(.67)
    ph=fh**2+Q(.35)**2*(1-Q(.125)*s)
    fl=Q(.22)
    fd=-Q(.45)-Q(.12)/s
    hl=-Q(.155)-Q(.47)*s
    hd=Q(.195)-Q(.27875)*s
    pl=Q(.128)-Q(.024)*s+Q(.1039)*s*s+df
    nu=Q(.984)-Q(1.35)*(1-s); nr=Q(1.35)*s
    A=u*(Q(.128)-Q(.048)*s+Q(.3117)*s*s+df)+(1-u)*(fh**2+Q(.35)**2*(1-Q(.25)*s))-et-(fh+u*(fl-fh))**2-dt*(hh+u*(hl-hh))**2
    H=u*pl+(1-u)*ph-et-z*F-sig
    L=uz*(pl-ph-etp-2*((fh+u*(fl-fh))*fd+dt*(hh+u*(hl-hh))*hd))
    nn=uz**2*(fd**2+dt*hd**2)
    C=Fz-nn; E=X*L; J=2*X*nn+Fx; Dx=-X*X*nn
    P=Q(.30)+Q(.20)*s**8
    c=Q(.053)+Q(.10)*(s-Q(.94))-P*de
    cs=Q(.10)-Q(1.6)*s**7*de
    cx=-Q(.03)*Tp*P
    bs=b*s; zz=x*z-a; delta=s*s-1+bs*x
    A+=bs*zz*(2*c+s*cs)
    H-=c*((s*s-1)*z+a*b*s)
    L+=2*c*(s*s+bs*x)+s*delta*cs+bs*zz*P
    C+=delta*P
    E-=3*bs*(c*z+cx*zz)
    J+=3*(bs*c+delta*cx)
    return A,H,L,C,E,J,Dx,nu,nr

# Section 3. All enclosures exact over rationals.
s=Q(.941); b=Q(.2534); df=Q(-.0752)
A,H,L,C,E,J,Dx,nu,nr=spec(b,df,s)
H+=sig
targets=[-.1337640,.1258462,-.1170538,1.3617521,-.1771041,-.2884992,-.3642776]
assert all(abs(v-Q(v0))<Q(.000002) for v,v0 in zip((A,H,L,C,E,J,Dx),targets))
S=R+nh*h; p=1-t*t
def data(r):
    m=(S-r)/42; V=(p-r*r)/42-m*m
    F=r**3+42*m**3+126*m*V-(x-t**3)
    err=F*F-QQ((42*40)**2,41)*V**3
    assert F>0 and V>0
    return m,V,err
a0,a1=Q(.64483839),Q(.64483840)
m0,v0,e0=data(a0);m1,v1,e1=data(a1)
assert e0<0<e1
# m,V decreasing since r>m.
hi1=Q(.11438000);lo1=Q(.11437997);hi0=Q(.0162930);lo0=Q(.0162928)
assert lo0<hi0<m1<=m0<lo1<hi1
assert (hi1-m0)**2>v0/41 and (lo1-m1)**2<v1/41
assert (m1-lo0)**2>41*v0 and (m0-hi0)**2<41*v1
# rational interval arithmetic
class I:
    def __init__(s,l,h=None):
        s.l,s.h=(l,l if h is None else h);assert s.l<=s.h
    def __add__(s,v):
        v=c(v);return I(s.l+v.l,s.h+v.h)
    __radd__=__add__
    def __neg__(s): return I(-s.h,-s.l)
    def __sub__(s,v): return s+(-c(v))
    def __rsub__(s,v): return c(v)+(-s)
    def __mul__(s,v):
        v=c(v);p=[a*b for a in [s.l,s.h] for b in [v.l,v.h]];return I(min(p),max(p))
    __rmul__=__mul__
    def __truediv__(s,v):
        v=c(v);assert v.l>0;return s*I(1/v.h,1/v.l)
    def __pow__(s,n):
        assert n>=0
        return (s*s**(n-1)) if n else I(QQ.one)
    def check(s,label,l,h):
        assert Q(l)<s.l<=s.h<Q(h),label
        print(label,float(s.l),float(s.h))
def c(v):return v if isinstance(v,I) else I(v)
slots=[(I(t),Q(.94),1),(I(a0,a1),Q(.36),1),(I(lo1,hi1),Q(.12),41),(I(lo0,hi0),Q(-.12),1)]
w=sum(y*vy*n for y,vy,n in slots)
l=I(a*sum(n*vy for y,vy,n in slots))-w*z
d=sum(y*y*vy*n for y,vy,n in slots)-w*x
K=I(sum(n*vy**2*(1 if y.l==t else 3) for y,vy,n in slots))-w*w
w.check('w',.99785,.99787);l.check('l',.09290,.09292);d.check('d',-.08043,-.08041);K.check('K',2.0910,2.0912)
hinge=I(QQ.zero)
for y,vy,n in slots:
    F,Gp=I(g(y.l),g(y.h)),I(gp(y.l),gp(y.h))
    div=I(QQ.zero) if y.l==t else ((F-g(t))/(y-t) if y.l>t else (I(g(t))-F)/(I(t)-y))
    hinge+=((Gp*(I(vy)-y*w)**2+div*2*vy**2-y*F*K)*nu+F*(I(vy)-y*w)*w*nr)*n
hinge.check('hinge',-.0568,-.0567)
(w*w*u+K*u+w*(l-d*X)*uz).check('dD',2,4)
score=w*w*A+w*l*L+l*l*C-w*d*E+l*d*J+d*d*Dx+K*(H-Q(.0307))+hinge
score.check('score',-.005,-.004)

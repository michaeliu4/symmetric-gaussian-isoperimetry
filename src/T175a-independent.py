from math import isqrt
from fractions import Fraction as F
Z=10**16
class I:
    def __init__(self,a,b=None):
        if b is not None:self.l,self.u=a,b
        else:
            x=F(str(a))*Z
            self.l=x//1;self.u=-((-x)//1)
        assert self.l<=self.u
    def __add__(a,b):
        b=wrap(b);return I(a.l+b.l,a.u+b.u)
    __radd__=__add__
    def __neg__(a):return I(-a.u,-a.l)
    def __sub__(a,b):return a+-wrap(b)
    def __rsub__(a,b):return wrap(b)+-a
    def __mul__(a,b):
        b=wrap(b);v=[x*y for x in (a.l,a.u) for y in (b.l,b.u)]
        return I(min(v)//Z,-(-max(v)//Z))
    __rmul__=__mul__
    def inverse(a):
        assert a.l>0
        return I(Z*Z//a.u,-(-Z*Z//a.l))
    def __truediv__(a,b):return a*wrap(b).inverse()
    def __rtruediv__(a,b):return wrap(b)*a.inverse()
    def __pow__(a,j):
        assert j==2
        return a*a
def wrap(v):return v if isinstance(v,I) else I(v)
def sq(r):
    a=wrap(r)
    return I(isqrt(a.l*Z),1+isqrt(a.u*Z))
def pos(r):return I(max(0,r.l),max(0,r.u))
def cap(z,t):return z-pos(z-t)
def ints(*s):return tuple(I(w)/1000 for w in s)

def bracket(a,b):return I(I(a).l,I(b).u)
c=I(.68); b=I(.245); a=I(.199); s=I(.88); BB=a*b; u=I(.25); q=s*s
tt=(1-c*c)/32
t=bracket(.12961481,.12961482)
assert (t.l*t.l//Z)<tt.l and (-(-t.u*t.u//Z))>tt.u
x=c*c*c+32*t*t*t; z=a*(c+32*t)
v1=I(.51);v2=I(.36);v0=(1-v1*t-v2*c)/(31*t)
K=v1*v1+3*(v2*v2+31*v0*v0)-1
l=a*(v1+v2+31*v0)-z
d=t*t*(v1+31*v0)+c*c*v2-x
de=q+b*s*x-1
J=(q-1)*(s*z+BB)+BB
v=b*u
CV=(I(1.26415)*v-I(.2156)*BB+I(.00935)*BB**2+I(.0539)*v*BB+I(.88006875)*v**2-I(.001375)*BB**2*BB+I(.007425)*v*BB**2+I(.013475)*v**2*BB+I(.107746875)*v**2*v)
Dupper=-(1+v+I(.50)*v*v)*(CV-I(.0000015)-(I(.125)+I(.002)*b*b)*u*u)-I(.00175)
assert Dupper.u<I(-.06831).l
gh=I(.33)*I(.73)**2*(I(.50)/I(.55))**2*(I(.50)/I(.55))
HG=I(.822)*(-c*gh*K+3*gh*(v2-c)**2/I(.50)+2*gh*v2*v2/(c-t))+I(1.35)*s*gh*(v2-c)
hs=-I(.155)-I(.47)*s+I(.00021)/I(.03)
def residual(D):
 P=s*(I(.128)-I(.024)*s+I(.1039)*s*s+D)+I(.00003)-I(.00005)/3-I(.00002)+I(.004)*(I(.90)-s)
 Ps=I(.128)-I(.048)*s+I(.3117)*s*s+D-I(.00005)/I(.03)+I(.001)-I(.004)
 return Ps-I(.22)**2-hs**2/(1-b*s*t)+(P/s-I(.035))*K+HG
old=residual(Dupper)
bonus=-(J/s)*K+2*b*s*(z*x-a)+2*(q+b*s*x)*l+3*b*s*d*(z+l)
lo=residual(I(-.07499))+I(.06)*bonus
assert old.u<I(-.0265).l
assert lo.l>I(.002148).u
for U in (x,z,K,J/s,HG,old,bonus,lo): print(U.l/Z,U.u/Z)

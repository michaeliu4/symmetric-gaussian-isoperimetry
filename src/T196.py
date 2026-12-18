from fractions import Fraction as R
from math import isqrt
def f(v):
    return R(str(v))
class I:
    def __init__(self,l,h=None):
        self.l=f(l);self.h=self.l if h is None else f(h)
        assert self.l<=self.h
    def __add__(x,y):
        y=it(y);return I(x.l+y.l,x.h+y.h)
    __radd__=__add__
    def __neg__(x):return I(-x.h,-x.l)
    def __sub__(x,y):return x+(-it(y))
    def __rsub__(x,y):return it(y)+(-x)
    def __mul__(x,y):
        y=it(y);ls=[u*v for u in (x.l,x.h) for v in (y.l,y.h)];return I(min(ls),max(ls))
    __rmul__=__mul__
    def __truediv__(x,y):
        y=it(y);assert y.l>0;return x*I(1/y.h,1/y.l)
    def __rtruediv__(x,y):return it(y)/x
    def __pow__(x,n):
        assert isinstance(n,int) and n>=0
        return I(1) if not n else x*(x**(n-1))
    def __str__(x):return str((float(x.l),float(x.h)))
def it(x):return x if isinstance(x,I) else I(x)
def sqrt(x):
    p=10**20; q=isqrt(int(p*p*x.l)); w=isqrt(int(p*p*x.h))+1
    return I(R(q,p),R(w,p))
n=35;t=I(.679);w=1-t*t;r=sqrt(w/n);x=t**3+w*r
k=(x-.2582)/.1218;T=k*(1.35-.35*k);z0=.93+.03*T;z=z0+.0001;a=z/(t+n*r)
M=(n+1)*a*a;s=I(.99999);q=s*s
nu=.984-1.35*(1-s);nr=1.35*s;c=.053+.10*(s-.94);mu=I(.04675)
G=I(.33)*I(.73)**2/I(.55)**3;g=G*(t-.18)**3;gp=3*G*(t-.18)**2
i=I(.457)
v=t+w*i;u=1-t*i;K=v*v+3*w*u*u-1;l=a*(w-t*n*r)*i;d=t*w*(t-r)*i
ga=mu*(t*t*v*v+(4*t*r-t*t)*w*u*u-1+2*t*t-2*t*(t*t*v+w*r*u))
hinge=nr*g*w*i+nu*gp*(w*i)**2+2*nu*g/(t-r)*w*u*u
def score(b,D):
    bs=b*s
    A=.128-.048*s+.3117*q+D-I(.22)**2-(.155+.47*s)**2/(1-bs*t)+bs*(z*x-a)*(2*c+s*.10)
    H=.128-.024*s+.1039*q+D-c*((q-1)*z+bs*a)-.006-nu*t*g
    mix=(2*c*(q+bs*x)+.10*s*(q-1+bs*x))*l+3*bs*c*(z+l)*d
    return A+H*K+mix+hinge+ga
U=.25083;V=.25342
bx=I(U,V)
print("x,a,y,M",x,a,a/bx,M)
print("l,d,K,ga,hinge",l,d,K,ga,hinge)
assert (.048384+.045/sqrt(I(15))+.0105).l>f(.07050)
D=-I(.07050)-.21*I(U)*(U-a)
assert D.h<f(-.07363)
print("Df upper",D)
mx=-1
for j in range(16):
 b=U+I(j,j+1)*(I(V)-U)/16
 val=score(b,I(-.07363))
 mx=max(mx,val.h)
print("score upper",float(mx))
assert mx<f(-.0005)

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

from itertools import pairwise,product
rows={4:(28,.026,.040,1.639,2.702,5.70,.30,1.37),8:(28,.035,.060,1.662,2.465,5.67,.30,1.37)}
def Imax(x,y):return I(max(x.l,y.l),max(x.u,y.u))
def Imin(x,y):return -Imax(-x,-y)
def clip(x,a,b):return Imax(a,Imin(b,x))
def bound(t,P,l0,l,e,g,E,row,b0,b,y0,Y,r0,r1):
 V,amp,phi,K,C,H0,D0,Wf=map(I,rows[row])
 u=(I(8)/3)/(phi*g)
 l=Imin(l,I(.1)/t)
 Y=Imin(Y,I(.99)-Imax(t*l0/I(1.432),t/I(3.100)))
 if Y.u<y0.l:return (Z,Z,Z)

 B=b*b*Y; a=b*Y; rho=I(.4628)-I(.110)*P; rp=I(.4628)-I(.110)*t; d=I(.4616)-I(.107)*P
 Ux=sq(Imin(I(1),rp*(1-I(.674)*I(1.303)*l0)/(d-I(.324531))))
 L=sq(l/I(.9375)); A=l+r1*L
 Q=Imax(I(.9339),1-b*b*(Y+l*P)); v=P*(l/2+r1*L+r1*r1/I(1.875)); m=sq(Q-b*b*v)
 h=P*A+Y*(1-m)
 rc=Imax(r0,I(.840)*L/I(5.222))
 N=b*b*(I(2.611)*(1-rc*rc)+I(.840)*(l+rc*L))/I(1.6925)
 Nx=P*(I(4)/3*(1-r0*r0)+I(.246)*A)/I(1.6925)
 mu=b*sq(((P+Y-b0*b0*Y*(Y+2*l0*t)+b*sq(Nx*v/Q))/(2*sq(Q)-1))**2+Nx)
 z=cap((mu+sq(mu*mu+4*b*sq(I(.62)*P)))**2/4,I(.300))
 z=Imax(z,b*b)
 mu=cap(mu,I(.382)); rs=z/sq(.8169)
 U0=1+(I(.0012)+e*e*Y*(1-I(1.9339)*b0*b0*Y))/d
 F=1/K+(C-K)/K**2*(1-Q)+D0*b*b*h
 bc=b*b*sq(rp*P*I(1.225))/(1-B)
 mu0=(1-E)*mu+E*I(.25)
 bm=clip(mu0/(I(1.9339)*y0),b0,b)
 g0=I(1.1424)*(1-bm*mu0)*sq(rho/(1-I(1.9339)*bm*bm*y0))
 Wmin=K-C*(1-Q)
 J=U0/(2*g)
 U=(I(.4815)-d)*U0
 gain=I(.895)+I(.105)*rs/m
 beta=gain*sq(Q)/m*sq(z*b*(sq(z)-I(.4815)*b))/(m-rs)
 assert (sq(z)-I(.97)*b).l>0 and (Wmin-I(.4815)*Wf).l>0
 kk=(Wmin*I(.674)/I(.4616)+Wf*I(.2969))/(2*g)
 AT=gain*sq(Q)/m*I(.4815)*b/(m-rs)
 S=[];ds=[]
 for T in [t,P]:
  te=e*b0*sq(T)
  C1=(1-E)**2*(u/3+mu/(4*te))+E**2*(V+I(2.702))/(2*g)
  c0=sq(Q)/m*sq(N*T)*sq(Ux**2+(e*a+(Ux+e*a)*rs/(m-rs))**2)+bc*b*sq(v)/m*T/P
  Z0=I(.22); A1=C1*(1+Z0); A2=C1*(1+1/Z0)*AT*AT
  D=kk-I(.297)*A2-A1*beta*beta;ds.append(D.l)
  C2=A2*U+A1*c0*c0*(kk-I(.297)*A2)/D
  W0=K-C*b0*b0*(y0+l0*T)+H0*b*b*(T*l+Y*(1-m))
  C3=(W0*U0-Wf*(I(.0199)+I(.107)*t)*U0-pos(e*(1-B)-bc)**2/F)/(2*g)
  Xr=I(.642)/(2*u)
  Yr=I(.278667)*L/(2*u)+H0*b*b*T*L*J
  rs0=clip(Yr/(2*Xr),r0,r1)
  Cr=Yr*rs0-Xr*rs0*rs0
  Ch=(bc*bc*(V+I(2.702))+I(11.021)*b*b*(T*A+Y*(1-m))*(Ux+e*a)**2)*E**2/(2*g)+e*a*(mu/m)**2*b*v/4*sq(T)/P
  lhs=min((g0*sq(ll)+e*(1-B*ll)*sq(T)-(I(.2401)*g/2+I(.1393335)/u+u*e*e*b*b*T/2)*ll).l for ll in [l0,l])
  S.append(lhs-(C2+C3+Ch+Cr+I(1.074)/u).u)
 guard=amp*g-b*sq(P*(1+e*e*Y*(1-I(1.9339)*b0*b0*Y)/rho))
 return min(S),guard.l,min(ds)

withs=[
 (1,8,375,650,200,3626,802,4),
 (1,8,650,925,177,2916,784,4),
 (8,40,375,650,339,3741,687,4),
 (8,40,650,925,341,3004,634,4),
 (40,80,375,650,490,4148,671,4),
 (40,80,650,925,421,3323,652,4),
 (80,118,375,650,503,4004,660,4),
 (80,118,650,925,534,3335,555,8),
 (118,155,375,650,718,4049,551,8),
 (118,155,650,925,614,3685,543,8),
 (155,190,375,650,736,4456,554,8),
 (190,230,375,650,986,5849,553,8),
 (230,267,375,650,1301,7727,558,8)]

for t,p,l0,l,e,g,E,row in withs:
 cuts=product(pairwise(ints(220,228,235,242,246)),pairwise(ints(500,680,760,810,860,900,940,990)),pairwise(ints(0,170,310,460,630,800,1000)))
 results=[bound(*ints(t,p,l0,l,e,g,E),row,*b,*y,*r) for b,y,r in cuts]
 ans=[min(a)*10**9//Z for a in zip(*results)]
 print(t,p,l0,l,row,*ans,flush=True)
 assert min(ans)>0

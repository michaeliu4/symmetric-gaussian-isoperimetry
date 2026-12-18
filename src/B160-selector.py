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
rows=[(28,.040,.105,1.69,2.64,3.88,.23,1.53),(28,.040,.12,1.61,2.38,3.80,.17,1.50),(28,.045,.125,1.70,2.54,3.32,.19,1.55),(28,.045,.135,1.66,2.40,3.02,.17,1.53),(28,.050,.147,1.685,2.403,2.88,.145,1.56),(28,.055,.172,1.66,2.186,1.91,.10,1.55)]
def Imax(x,y):return I(max(x.l,y.l),max(x.u,y.u))
def Imin(x,y):return -Imax(-x,-y)
def clip(x,a,b):return Imax(a,Imin(b,x))
def bound(t,P,l0,l,e,g,E,row,b0,b,y0,Y,r0,r1):
 V,amp,phi,K,C,H0,D0,Wf=map(I,rows[row])
 u=(I(8)/3)/(phi*g)
 l0=Imax(l0,I(.1)/P)
 Y=Imin(Y,I(.99)-Imax(Imax(I(.1),t*l0)/I(1.432),t/I(3.100)))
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
 (.100,.122,.72,.82,.545,2.818,.418,1),
 (.100,.122,.82,.88,.549,2.803,.416,1),
 (.100,.122,.88,.9241,.408,2.662,.473,0),
 (.122,.150,.60,.72,.680,3.289,.433,0),
 (.122,.150,.72,.82,.650,3.190,.434,0),
 (.122,.150,.82,.88,.593,3.064,.435,0),
 (.122,.150,.88,.9241,.523,3.030,.446,0),
]
if __name__=='__main__':
 for box in withs:
  *par,row=box
  cuts=product(pairwise(map(I,[.22,.228,.235,.242,.246])),pairwise(map(I,[.5,.68,.76,.81,.86,.90,.94,.99])),pairwise(map(I,[0,.17,.31,.46,.63,.8,1])))
  results=[bound(*map(I,par),row,*b,*y,*r) for b,y,r in cuts]
  ans=[min(x)*10**9//Z for x in zip(*results)]
  assert min(ans)>0
  print(box,*ans,flush=True)

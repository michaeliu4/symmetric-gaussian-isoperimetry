# T170 §0
from fractions import Fraction as Fr
def rr(a):return Fr(str(a))
def gate(h,U,T,x):
 v=T*(rr(.539)+rr(1.065)*x+rr(.526)*x*x)
 n=T*(rr(2.374)*(1-x*x)+rr(.22)*(rr(1.077)+rr(1.065)*x))/rr(1.725)
 D=1-rr(.403)*v
 Z=rr(.0484)*(n+(rr(1.21)-rr(.403)*v)*U*U+rr(.301)*U**3)
 if h:
  return D*(U-(rr(.4645)-rr(.0808)*T)-rr(.75)*(U-rr(.48)))-Z
 return D*(rr(.25)*U+rr(.75)*rr(.48635)-(rr(.4685)-rr(.0825)*T))-rr(1.02475)*Z
for h in [0,1]:
 for U in map(rr,[.48,1.928]):
  for T in map(rr,[0,.32]):
   f=lambda x:gate(h,U,T,x)
   a=(f(1)+f(-1))/2-f(0);bb=(f(1)-f(-1))/2
   vals=[f(0),f(1)]
   if a>0 and 0<-bb<2*a: vals.append(f(-bb/(2*a)))
   assert min(vals)>0
   print('floor',h,U,T,min(vals)*10**9//1)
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
rows=[[28,0.018,0.025,1.594,2.336,6.52,0.3,1.37],[28,0.022,0.025,1.62,2.682,8.15,0.3,1.37],[28,0.022,0.04,1.577,2.489,7.3,0.3,1.37],[28,0.026,0.04,1.639,2.702,5.7,0.3,1.37],[28,0.022,0.06,1.522,2.255,6.36,0.3,1.37],[28,0.026,0.06,1.573,2.515,5.1,0.3,1.37],[28,0.03,0.06,1.624,2.489,5.11,0.3,1.37],[28,0.035,0.06,1.662,2.465,5.67,0.3,1.37],[28,0.026,0.08,1.505,2.342,5.8,0.3,1.37],[28,0.03,0.08,1.563,2.323,4.53,0.3,1.37],[28,0.035,0.08,1.604,2.302,4.56,0.3,1.37],[28,0.03,0.1,1.506,2.173,4.04,0.3,1.37],[28,0.035,0.1,1.548,2.154,4.05,0.3,1.37],[28,0.04,0.1,1.574,2.14,4.05,0.3,1.37]]
def Imax(x,y):return I(max(x.l,y.l),max(x.u,y.u))
def Imin(x,y):return -Imax(-x,-y)
def clip(x,a,b):return Imax(a,Imin(b,x))
def bound(t,P,l0,l,e,g,E,row,b0,b,y0,Y,r0,r1):
 V,amp,phi,K,C,H0,D0,Wf=map(I,rows[row])
 u=(I(60)/23)/(phi*g)
 l0=Imax(l0,I(.01)/P);l=Imin(l,I(.1)/t);assert l0.l<=l.u

 if Y.u<y0.l:return (Z,Z,Z)

 B=b*b*Y; a=b*Y; rho=I(.4685)-I(.0825)*P; rp=I(.4685)-I(.0825)*t; d=I(.4645)-I(.0808)*P
 Ux=sq(Imin(I(1),rp*(1-I(.75)*I(1.097)*l0)/(d-I(.36))))
 L=sq(l/I(.9516)); A=l+r1*L
 Q=1-b*b*(Y+l*P); v=P*(l/2+r1*L+r1*r1/I(1.9032)); m=sq(Q-b*b*v)
 h=P*A+Y*(1-m)
 rc=Imax(r0,I(.738)*L/I(5.222))
 N=b*b*(I(2.611)*(1-rc*rc)+I(.738)*(l+rc*L))/I(1.725)
 Nx=P*(I(4)/3*(1-r0*r0)+I(.22)*A)/I(1.725)
 mu=b*sq(((P+Y-b0*b0*Y*(Y+2*l0*t)+b*sq(Nx*v/Q))/(2*sq(Q)-1))**2+Nx)
 z=cap((mu+sq(mu*mu+4*b*sq(I(.62)*P)))**2/4,I(.25))
 mu=cap(mu,I(.336)); rs=z/sq(.846)
 U0=1+(I(.004)+e*e*Y*(1-I(1.944)*b0*b0*Y))/d
 F=1/K+(C-K)/K**2*(1-Q)+D0*b*b*h
 bc=b*b*sq(rp*P*I(1.183))/(1-B)
 mu0=(1-E)*mu+E*I(.223607)
 bm=clip(mu0/(I(1.944)*y0),b0,b)
 g0=I(1.0478)*(1-bm*mu0)*sq(rho/(1-I(1.944)*bm*bm*y0))
 Wmin=K-C*(1-Q)
 J=U0/(2*g)
 U=(I(.48)-d)*U0
 gain=I(.895)+I(.105)*rs/m
 beta=gain*sq(Q)/m*sq(z*b*(sq(z)-I(.48)*b))/(m-rs)
 assert (sq(z)-I(.97)*b).l>0 and (Wmin-I(.48)*Wf).l>0
 kk=(Wmin*I(.75)/I(.465)+Wf*I(.225))/(2*g)
 AT=gain*sq(Q)/m*I(.48)*b/(m-rs)
 S=[];ds=[]
 for T in [t,P]:
  te=e*b0*sq(T)
  C1=(1-E)**2*(u/3+mu/(4*te))+E**2*(V+I(2.16))/(2*g)
  c0=sq(Q)/m*sq(N*T)*sq(Ux**2+(e*a+(Ux+e*a)*rs/(m-rs))**2)+bc*b*sq(v)/m*T/P
  Z0=I(.22); A1=C1*(1+Z0); A2=C1*(1+1/Z0)*AT*AT
  D=kk-I(.225)*A2-A1*beta*beta;ds.append(D.l)
  C2=A2*U+A1*c0*c0*(kk-I(.225)*A2)/D
  W0=K-C*b0*b0*(y0+l0*T)+H0*b*b*(T*l+Y*(1-m))
  C3=(W0*U0-Wf*(I(.0155)+I(.0808)*t)*U0-pos(e*(1-B)-bc)**2/F)/(2*g)
  Xr=I(1.168)/(2*u)
  Yr=I(.24)*L/(2*u)+H0*b*b*T*L*J
  rs0=clip(Yr/(2*Xr),r0,r1)
  Cr=Yr*rs0-Xr*rs0*rs0
  Ch=(bc*bc*(V+I(2.16))+I(8.8)*b*b*(T*A+Y*(1-m))*(Ux+e*a)**2)*E**2/(2*g)+e*a*(mu/m)**2*b*v/4*sq(T)/P
  lhs=min((g0*sq(ll)+e*(1-B*ll)*sq(T)-(I(.2401)*g/2+I(.12)/u+u*e*e*b*b*T/2)*ll).l for ll in [l0,l])
  S.append(lhs-(C2+C3+Ch+Cr+I(1.051)/u).u)
 guard=amp*g-b*sq(P*(1+e*e*Y*(1-I(1.944)*b0*b0*Y)/rho))
 return min(S),guard.l,min(ds)

for i in [0,1,3,7]:
 _,_,_,K,C,H0,*_=map(F,map(str,rows[i]))
 # w-1.37q ≥ 0 from (K-1.37)+(C-1.37)(s²−1)+H₀(s−1)²
 assert (K-F("1.37"))*(C+H0-F("1.37")) >= (C-F("1.37"))**2
withs=[
(9,45,30,350,280,4250,700,0),
(9,45,350,650,290,3250,700,0),
(9,45,650,1077,240,2880,700,0),
(45,100,30,350,950,6600,700,0),
(45,100,350,650,510,3950,700,1),
(45,100,650,1077,410,3100,600,3),
(100,140,30,650,600,4950,700,1),
(100,140,650,1077,490,2950,500,7),
(140,200,30,350,940,7500,700,1),
(140,200,350,850,580,3700,500,7),
(200,316,30,650,900,5800,500,7)]
for t,p,l0,l,e,g,E,row in withs:
 cuts=product(pairwise(ints(200,210,217,220)),pairwise(ints(500,690,760,800,840,880,910,940,1000)),pairwise(ints(0,190,325,465,650,1000)))
 results=[bound(*ints(t,p,l0,l,e,g,E),row,*b,*y,*r) for b,y,r in cuts]
 ans=[min(a)*10**9//Z for a in zip(*results)]
 print(t,p,l0,l,*ans)
 assert min(ans)>0
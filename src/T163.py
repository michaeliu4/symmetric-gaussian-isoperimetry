import sympy as S
from math import comb
s=S.symbols('s')
q=s*s;H=(s-1)**2*(1+s)
r=lambda x:S.Rational(str(x))
def check(xx,a,b,k=0):
 out=[]
 for c in xx:
  pol=S.Poly(c,s)
  if pol.is_zero:return k
  n=pol.degree()
  y=S.Poly(c.subs(s, a+s if b is None else a+(b-a)*s).expand(),s)
  if b is None:
   if min(y.all_coeffs())>=0:return k
   continue
  cc=[y.nth(i)/comb(n,i) for i in range(n+1)]
  if all(sum(comb(j,i)*cc[i] for i in range(j+1))>=0 for j in range(n+1)):return k
 assert b!=None and k<12,(a,b,k)
 t=(a+b)/2
 return max(check(xx,a,t,k+1),check(xx,t,b,k+1))
def test(xx,v):
 return max([check(xx,r(a),r(b) if b!=None else None) for a,b in v])

rows=[(28,.045,.09,1.685,2.65,4.80,.22,1.56),(36,.055,.115,1.662,2.515,3.74,.19,1.53),(44,.065,.14,1.67,2.373,2.41,.15,1.53),(52,.080,.17,1.72,2.024,1.17,.04,1.66)]
for row in rows:
 V,amp,phi,K0,C0,H0,D0,Wf=map(r,row)
 D=K0+C0*(q-1)+H0*H
 A=S.cancel((D*(1/K0+(1/K0-C0/K0**2)*(q-1)+D0*H)-q)/(s-1)**2)
 e=[test([D-Wf*q],[(0,1),(1,2),(2,None)]),test([A],[(0,1),(1,2),(2,None)])]
 for a,a1,w,t,c in [(0,.24,.60,.65,.135),(.24,.3,.50,.65,.135),(.30,.35,.40,.65,.135),(.35,.38,.30,.7,.135),(.38,.4,.36,.7,.135),(.4,.45,.33,.7,.135),(.45,.5,.31,.65,.135),(.5,.708,.10,.30,.19),(.707,1,0,0,.19)]:
  a,a1,w,t,c=map(r,[a,a1,w,t,c]);res=[]
  for i,tail in enumerate([0,r(.02)*(s-1)**4,r(.11)*s]):
   u,v=(16*w,(1+q)**2*(3+q)) if not i else (w*(q*q+t*q*(q-1)+t*t*(q-1)**2/2),s**9)
   A=u+(r(.012)+phi)*v
   for d in [max(0,a-r(.20)),max(a1-r(.147),r(.20) if a==0 else 0)]:
    for left in ([True,False] if i else [True]):
     Q=(V+(0 if left else r(8.8)*(s-4)))*(1+s)-r(.04)/r(.00288)
     B=((tail+c*d*d)*Q-q*(1+s)*d*d);P=A*B+amp*amp*Q*(A*D-v)
     z=[(0,1)] if not i else ([(1,2),(2,4)] if left else [(4,6),(6,None)])
     res.append(max(test([B],z),test([P],z)))
  e.append(max(res))
 
 print(V,e)

# G183, exact arithmetic; Python 3. Every elementary operation directed to 16 places.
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
rows=[(28,.045,.09,1.685,2.65,4.80,.22,1.56),(36,.055,.115,1.662,2.515,3.74,.19,1.53),(44,.065,.14,1.67,2.373,2.41,.15,1.53),(52,.080,.17,1.72,2.024,1.17,.04,1.66)]
def Imax(x,y):return I(max(x.l,y.l),max(x.u,y.u))
def Imin(x,y):return -Imax(-x,-y)
def clip(x,a,b):return Imax(a,Imin(b,x))
def bound(t,P,l0,l,e,g,E,row,b0,b,y0,Y,r0,r1):
 V,amp,phi,K,C,H0,D0,Wf=map(I,rows[row])
 u=I(2.575)/(phi*g)
 Y=cap(cap(cap(Y,1-t/I(2.05)),I(1.187)-t),1-I(.118)*b0*b0-t*l0/I(1.733))
 if Y.u<y0.l:return (Z,Z,Z)
 R0,R1=next((I(a),I(d)) for k,a,d in [(.25,.086,.206),(.30,.107,.234),(.38,.152,.282)] if P.u<=I(k).u)
 vmin=pos((l0-1-R0)/(R1-R0)); Ux=sq(1-vmin)
 B=b*b*Y; a=b*Y; rho=I(.4738)-I(.067)*P; rp=I(.4738)-I(.067)*t; d=I(.4722)-I(.0656)*P
 L=sq(l/I(.96)); A=l+r1*L
 Q=1-b*b*(Y+l*P); v=P*(l/2+r1*L+r1*r1/I(1.92)); m=sq(Q-b*b*v)
 h=P*A+Y*(1-m)
 rc=Imax(r0,I(.627)*L/I(5.222))
 N=b*b*(I(2.611)*(1-rc*rc)+I(.627)*(l+rc*L))/I(1.75)
 Nx=P*(I(4)/3*(1-r0*r0)+I(.20)*A)/I(1.75)
 mu=b*sq(((P+Y-b0*b0*Y*(Y+2*l0*t)+b*sq(Nx*v/Q))/(2*sq(Q)-1))**2+Nx)
 z=cap((mu+sq(mu*mu+4*b*sq(I(.62)*P)))**2/4,I(.238))
 mu=cap(mu,I(.288)); rs=z/sq(.854)
 U0=1+(I(.0016)+e*e*Y*(1-I(1.949)*b0*b0*Y))/d
 F=1/K+(C-K)/K**2*(1-Q)+D0*b*b*h
 bc=b*b*sq(rp*P*I(1.174))/(1-B)
 mu0=(1-E)*mu+E*I(.20)
 bm=clip(mu0/(I(1.949)*y0),b0,b)
 g0=(1-bm*mu0)*sq(rho/(1-I(1.949)*bm*bm*y0))
 Wmin=K-C*(1-Q)
 J=U0/(2*g)
 U=(I(.485)-d)*U0
 beta=sq(Q)/m*sq(z*b*(sq(z)-I(.485)*b))/(m-rs)
 assert (sq(z)-I(.97)*b).l>0 and (Wmin-I(.485)*Wf).l>0
 kk=(Wmin*I(.741)/I(.473)+Wf*I(.239))/(2*g)
 AT=sq(Q)/m*I(.485)*b/(m-rs)
 S=[];ds=[]
 for T in [t,P]:
  te=e*b0*sq(T)
  C1=(1-E)**2*(u/3+mu/(4*te))+E**2*(V+I(2.16))/(2*g)
  c0=sq(Q)/m*sq(N*T)*sq(Ux**2+(e*a+(Ux+e*a)*rs/(m-rs))**2)+bc*b*sq(v)/m*T/P
  Z0=I(.185); A1=C1*(1+Z0); A2=C1*(1+1/Z0)*AT*AT
  D=kk-I(.245)*A2-A1*beta*beta;ds.append(D.l)
  C2=A2*U+A1*c0*c0*(kk-I(.245)*A2)/D
  W0=K-C*b0*b0*(y0+l0*T)+H0*b*b*(T*l+Y*(1-m))
  C3=(W0*U0-Wf*(I(.0128)+I(.0656)*t)*U0-pos(e*(1-B)-bc)**2/F)/(2*g)
  Xr=I(.913)/(2*u)
  Yr=I(.264)*sq(l)/(2*u)+H0*b*b*T*L*J
  rs0=clip(Yr/(2*Xr),r0,r1)
  Cr=Yr*rs0-Xr*rs0*rs0
  Ch=(bc*bc*(V+I(2.16))+I(8.8)*b*b*(T*A+Y*(1-m))*(Ux+e*a)**2)*E**2/(2*g)+e*a*(mu/m)**2*b*v/4*sq(T)/P
  lhs=min((g0*sq(ll)+e*(1-B*ll)*sq(T)-(I(.2401)*g/2+I(.129)/u+u*e*e*b*b*T/2)*ll).l for ll in [l0,l])
  S.append(lhs-(C2+C3+Ch+Cr+I(1.037)/u).u)
 guard=amp*g-b*sq(P*l*U0)
 return min(S),guard.l,min(ds)
withs=[
(200,225,550,920,786,3302,436,0),(200,225,920,1020,730,3188,435,0),
(200,225,1020,1079,704,3130,434,0),(200,225,1079,1136,678,3052,434,0),
(200,225,1136,1174,675,2757,337,1),
(225,250,550,920,834,3647,438,0),(225,250,920,1020,770,3464,436,0),
(225,250,1020,1079,742,3380,435,0),(225,250,1079,1136,712,3276,434,0),
(225,250,1136,1174,719,3013,335,1),
(250,275,550,850,975,4298,439,0),(250,275,850,1020,800,3657,438,0),
(250,275,1020,1120,855,3129,328,1),(250,275,1120,1174,802,3114,330,1),
(275,310,550,850,1129,4070,333,1),(275,310,850,1020,943,3480,332,1),
(275,310,1020,1120,893,3380,330,1),(275,310,1120,1174,972,3014,252,2),
(310,340,550,850,1274,4739,334,1),(310,340,850,1020,1017,3887,332,1),
(310,340,1020,1120,1063,3440,254,2),(310,340,1120,1174,1042,3426,254,2),
(340,380,550,850,1482,4729,258,2),(340,380,850,1020,1185,3863,257,2),
(340,380,1020,1120,1114,3747,251,2),(340,380,1120,1174,1258,3376,194,3)]
for t,p,l0,l,e,g,E,row in withs:
 cuts=product(pairwise(ints(150,180,190,195,200)),pairwise(ints(500,720,800,840,880,1000)),pairwise(ints(0,230,400,580,780,1000)))
 results=[bound(*ints(t,p,l0,l,e,g,E),row,*b,*y,*r) for b,y,r in cuts]
 ans=[min(a)*10**9//Z for a in zip(*results)]
 print(t,p,l0,l,*ans)
 assert min(ans)>0

# G182, exact arithmetic; Python 3. Every elementary operation directed to 16 places.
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
rows=[ints(25,18,1594,742,6520),ints(25,22,1620,1062,8150),ints(40,22,1577,912,7300)]
def replay(ll,l,u,row,e,k,bm,b,y,Y,final):
    phi,Hcap,K,A,H=rows[row]
    lT,T=ints(40,80);p0=I('.4738')-I('.067')*T
    Y=cap(Y,1-lT/I('2.05'))
    v=T*(l/2+1/I('1.92')+sq(l/I('.96')))
    Q=1-b*b*(Y+T*l)
    m=sq(Q-b*b*v)
    F=T*(I(4)/3+I('.2')*(l+sq(l/I('.96'))))/I('1.75')
    mu=b*sq(F+((T+Y-bm**2*Y*(Y+2*ll*lT)+b*sq(F*v/Q))/(2*sq(Q)-1))**2)
    z=((mu+sq(mu*mu+4*b*sq(I('.62')*T)))/2)**2
    rm=z/sq('.854')
    cm=b*b*sq(I('.4738')*T*I('1.134'))/(1-b*b*Y)
    n=I('1.493')+I('.39')*l
    h=T*(l+sq(l/I('.96')))+Y*(1-m)
    C=Y*(1-I('1.949')*bm**2*Y)/p0
    mm=cap(bm+pos((I('.2')+mu)/(I('3.898')*y)-bm),b)
    slope=(1-mm*(I('.2')+mu)/2)*sq(p0/(1-I('1.949')*mm**2*y))
    assert (sq(z)-I('.97')*b).l>0 and (C-I('.96')).l>0
    fp=I('.64') if final else 1+C*e*e
    guard=Hcap-k*b*sq(T*l*fp)
    assert guard.l>0
    U=I('.4738')*(I('.039')+I('.095')*u*u);du=I('.4738')*I('.095')
    ep=I('.4738')+U-I('.485')*(1-u*u);de=du+I('.485')
    z0=I('.485')*b*sq(U)/(m-rm);z1=sq(z*ep*b*(sq(z)-I('.485')*b))/(m-rm)
    margin=[]
    for x in [lT,T]:
        w=b*sq(n*x*(1-u*u)*(1+rm**2/(m-rm)**2))
        sj=sq(Q)/m*(w+z0+z1)+cm*b*sq(v)/m*(x/T)
        dj=sq(Q)/m*(-w/(1-u*u)+z0*du/U+z1*de/ep)/2
        R1=2*sj*dj; R0=sj*sj-u*u*R1
        ii=1/K+A*b*b*(Y+l*T)/K**2+I('.30')*b*b*h
        hh=x*(l+sq(l/I('.96')))+Y*(1-m)
        W=K-(K+A)*bm**2*(y+ll*lT)+H*b*b*hh
        LX=I('7.662')+I('2.575')/(6*phi)
        D=LX*R1+mu/sq(2)*dj/k
        assert D.l>0 and (W-D).l>0
        Wf=W*(1+e*e*C+e*e*(C-I('.96'))*D/(W-D)) if not final else I('.64')*W+I('.36')*D
        P2=Wf-(pos(e*(1-b*b*Y)-cm))**2/ii+I('2.575')/phi*(e**2*b*b*l*x)+LX*R0+I('7.662')*cm*cm+I('3.193')*b*b*hh
        score=2*k*(slope-mu/sq(8)*(sj-u*u*dj))-k*k*P2-I('.2401')
        for l1 in (ll,l):
            val=score+2*k*e*(1-b*b*Y*l)*sq(x/l1)-phi*(I('.80544')/l1+I('.10762'))
            assert val.l>0
            margin.append(val.l)
    return min(margin),guard.l
for L,R,c,i,e,k in [(150,450,550,0,550,370),(450,800,380,1,340,370),(800,980,380,2,280,360),(980,1074,380,2,290,345),(1074,1134,380,2,0,400)]:
    a=[]
    for bm,b in [(150,190),(190,200)]:
        for y,Y in [(500,780),(780,870),(870,920),(920,1000)]:
            a.append(replay(*ints(L,R,c),i,*ints(e,k,bm,b,y,Y),e==0))
    print(L,min(w for w,h in a)//10**7,min(h for w,h in a)//10**7)

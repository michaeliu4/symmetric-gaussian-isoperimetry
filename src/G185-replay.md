# G185, exact arithmetic; Python 3. Every elementary operation directed to 16 places.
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
rows=[
 (25,18,1594,742,6520),
 (25,22,1620,1062,8150),
 (40,22,1577,912,7300),
 (40,26,1639,1063,5700),
 (60,22,1522,733,6360),
 (60,26,1573,942,5100),
 (60,30,1624,865,5110),
 (60,35,1662,803,5670),
 (80,26,1505,837,5800),
 (80,30,1563,760,4530),
 (80,35,1604,698,4560),
 (100,30,1506,667,4040),
 (100,35,1548,606,4050),
 (100,40,1574,566,4050)
]

rows=[ints(*row) for row in rows]
def bound(lT,T,ll,l,u,row,e,k,bm,b,y,Y,ra,rb):
    phi,Hcap,K,A,H=rows[row-1]
    assert row in (8,14)
    p0=I('.4738')-I('.067')*T; p1=I('.4738')-I('.067')*lT
    Y=cap(cap(cap(Y,1-lT/I('2.05')),I('1.187')-lT),1-I('.118')*bm**2-ll*lT/I('1.733'))
    if Y.u<y.l:return None
    v=T*(l/2+rb**2/I('1.92')+rb*sq(l/I('.96')))
    Q=1-b*b*(Y+T*l)
    m=sq(Q-b*b*v)
    F=T*(I(4)/3*(1-ra**2)+I('.2')*(l+rb*sq(l/I('.96'))))/I('1.75')
    mu=b*sq(F+((T+Y-bm**2*Y*(Y+2*ll*lT)+b*sq(F*v/Q))/(2*sq(Q)-1))**2)
    mu=cap(mu,b*sq(I("2.07")))
    z=cap(((mu+sq(mu*mu+4*b*sq(I('.62')*T)))/2)**2,I('.238'))
    rm=z/sq('.854')
    n1=T*(I('2.374')*(1-ra**2)+I('.2')*(l+rb*sq(l/I('.96'))))/I('1.75')
    AA=I('1.12')*Q/(Q-z);HH=b*b*v*(1+1/I('.12'))/(Q-z)
    c0=b*(sq(z)+I('.485')*b)
    d0=1-HH-(AA-HH)*c0
    ee=b*b*n1+(AA-HH)*((I('.485')*b)**2-I('.485')*c0)
    assert (AA-HH).l>0 and ee.u<0 and (d0-I('.3')).l>0
    r1=(AA-HH)*c0/d0;r0=r1+ee/(p1*d0)
    if ll.l>(1+r1).u:return None
    cm=b*b*sq(p1*T*(1+r1))/(1-b*b*Y)
    rc=ra+pos(I('.627')*sq(l/I('.96'))/I('5.222')-ra)
    n=T*(I('2.611')*(1-rc**2)+I('.627')*(l+rc*sq(l/I('.96'))))/I('1.75')
    h=T*(l+rb*sq(l/I('.96')))+Y*(1-m)
    C=Y*(1-I('1.949')*bm**2*Y)/p0
    mm=cap(bm+pos((I('.2')+mu)/(I('3.898')*y)-bm),b)
    slope=(1-mm*(I('.2')+mu)/2)*sq(p0/(1-I('1.949')*mm**2*y))
    assert (sq(z)-I('.97')*b).l>0 and (C-I('.96')).l>0 and (m-mu).l>0
    guard=Hcap-k*b*sq(T*l*(1+C*e**2))
    assert guard.l>0
    U=p1*(r0+(r1-r0)*u*u);du=p1*(r1-r0)
    cs=bm*sq(p0*lT*ll); delta=e*b*Y
    U0=U-2*e*bm*y*cs+delta**2
    assert (U0-du*u*u).l>0
    cE=p1+U-2*e*bm*y*cs+e*e*Y*(1-bm**2*Y)
    CA=p1+e*e*Y*(1-I('1.949')*bm**2*Y)
    z0=I('.485')*b*sq(U0)/(m-rm)
    zs=sq(1-u*u);zsq=(delta*m+rm*zs)/(m-rm)
    Bl=sq(Q)/m*sq(z*b*(sq(z)-I('.485')*b))/(m-rm)
    ii=1/K+A*b*b*(Y+l*T)/K**2+I('.30')*b*b*h
    margin=[];den=[]
    for x in [lT,T]:
        w=b*sq(n*x/T*(1-u*u+zsq**2))
        sj=sq(Q)/m*(w+z0)+cm*b*sq(v)/m*(x/T)
        dj=sq(Q)/m*(-w*(1+zsq*rm/(m-rm)/zs)/(1-u*u+zsq**2)+z0*du/U0)/2
        hh=x*(l+rb*sq(l/I('.96')))+Y*(1-m)
        W=K-(K+A)*bm**2*(y+ll*lT)+H*b*b*hh
        LX=I('7.54')+I('2.575')/(6*phi)+mu/(8*e*k*bm*sq(ll*x))
        D0=W/I('.485');D=D0-LX*Bl**2
        assert D.l>0
        assert (D0-I('1.5')).l>0
        cst=D0*cE-I('1.5')*(cE-CA)+D0/D*LX*sj**2+I('2.2')*b*b*hh*(zs+delta)**2
        sl=(D0-I('1.5'))*du+D0/D*LX*2*sj*dj-I('2.2')*b*b*hh*(1+delta/zs)
        vmin=pos((ll-1-r0)/(r1-r0))
        P2=cst+sl*(vmin-u*u)+pos(sl*(1-vmin))-(pos(e*(1-b*b*Y)-cm))**2/ii+I('2.575')/phi*(e**2*b*b*l*x)+I('7.54')*cm*cm
        score=2*k*(slope-delta*mu**2*b*v/(4*m*m*sq(lT*ll)))-k*k*P2-I('.2401')
        for l1 in (ll,l):
            rj=ra+pos(I('.264')*sq(l1)/I('1.826')-ra)
            jdiv=(I('2.074')+I('.258')*l1+I('.264')*sq(l1)*rj-I('.913')*rj**2)/(I('2.575')*l1)
            val=score+2*k*e*(1-b*b*Y*l)*sq(x/l1)-phi*jdiv
            assert val.l>0
            margin.append(val.l)
        den.append(D.l)
    return min(margin),guard.l,min(den)
def adj(*cuts):return list(zip(cuts,cuts[1:]))
for lo,hi,trials in [[200,250,[[8,700,260,0],[14,650,290,0],[14,625,290,0],[14,700,270,600]]],[250,275,[[14,775,270,0],[14,700,270,0],[14,725,260,0],[14,750,250,600]]],[275,300,[[14,775,260,0],[14,700,260,0],[14,725,250,0],[14,750,240,600]]],[300,318,[[14,850,240,0],[14,775,240,0],[14,750,240,0],[14,775,230,500]]]]:
    for (L,R),(i,e,k,c) in zip(adj(450,950,1060,1120,1174),trials):
        a=[]
        for bm,b in adj(150,183,195,200):
            for y,Y in adj(500,720,770,810,840,870,900,1000):
                for ra,rb in adj(0,350,600,1000):
                    v=bound(*ints(lo,hi,L,R,c),i,*ints(e,k,bm,b,y,Y,ra,rb))
                    if v:a.append(v)
        print(lo,L,len(a),*[min(q)//10**7 for q in zip(*a)])
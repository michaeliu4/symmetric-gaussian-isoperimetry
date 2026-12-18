# Reproduce the scalar substitutions in S98zzzx. No search or sampling.
from fractions import Fraction
from math import isqrt
F=lambda q:Fraction(str(q))
G=10**11
def up(q): return Fraction(-((-q.numerator*G)//q.denominator),G)
def rt(q): return Fraction(1+isqrt(q.numerator*G**2//q.denominator),G)
def out(*a): print(' '.join('%.9f'%x for x in a))
b,p=map(F,[.2591,.262]); r=F(.47)*b; eta=F(.945)
d=39; A,Y,H,Q=map(F,[.183,.705,.349,.951])
assert d*A*A>F(1.30) and d*b*b*Y*Y>F(1.30) and p*p*Y<1-Q
assert 47*F(.143)**2+p*F(.143)<1
C=F(1.915)/F(4.224); h=p*(F(.732)+F(.075)*F(1.1))/F(4.224)
def center(c,T,a):
    w=1/(1-p*c)
    J=up((rt(2/F(1.6725)*(F(1.915)+h*F(4.224)*(w+rt(w/F(.93)))))+rt(1/F(.93)))**2)
    return up((a+p*(1+p*rt(w*J)/2)*T/Q)/(F(.975)*(1-p*p*w*T/Q)))
assert F(.975)**2<Q
def slope(mu,y):
    B=p*p*y
    return up((h+p*p*F(.33)*(F(6.4)/F(1.6725)-1)+B*(1-C/2)+(h+p*mu+C*B)**2/(4*C*(1-B/2)))/(1-C))
T,c=F(1.03),F(1.90)
for i in range(6):
    w=1/(1-p*c); mu=center(c,T,A); j=slope(mu,Y)
    assert j*w<1
    T=up(F(.604)*H/(1-j*w)); X=p*p*(Y+w*T); m=1/(2+w*X)
    c=A+rt(T/m)
    out(mu,j,T,X,m,c)
assert c<F(1.07) and j<F(.307) and X<F(.084) and m>F(.47) and T<F(.367)
assert (1-p*p*Y)**2*(1+F(.10)*b)**2>eta
assert F(.50565)-F(.0172)*(Y+w*T)>F(.484)
assert F(.262)**2*T*w/eta<F(.04)
rows=[
(.484,1.07,.307,.245,.027,.31),
(.487,.94,.301,.219,.022,.29),
(.489,.78,.297,.198,.018,.26),
(.490,.68,.295,.185,.016,.25)]
for i,row in enumerate(rows):
    g,c,j,K,R,v=map(F,row)
    y=up((rt(1+4*d*(1+K)/b**2)-1)/(2*d))
    z=1/y-b*b*(1+d*g)
    # Round z UP independently
    z=1/(y-F(.0000000001))-b*b*(1+d*g)
    w=1/(1-p*c); e=F(.604)/(1/w-j)
    U=lambda l:3*p*p/eta*(w*(F(.604)+j*l)-l)
    h1=lambda l:g/y-p*p*l-U(l)
    h2=lambda l:F(.604)-g+(j+g*p*p)*l+(2*y-g)*U(l)
    assert U(0)<F(.185) and p*p*e<F(.185)
    B0=K*h1(0)**2-z*h2(0)
    B1=K*h1(0)*h1(e)-z*(h2(0)+h2(e))/2
    B2=K*h1(e)**2-z*h2(e)
    assert min(B0,B1,B2)>F(.00050)
    T=K*(F(.604)+j*e)
    G0=p*p*w*T/eta; assert G0<R
    f=(rt(4*v*(1-v)+p*p*v*v)+p*v)/2
    E=b*(v-b*y*f)**2/(f*(1-F(.143)*f)); assert E>R
    cp=max(t/(1-v+b*t)+R/t*(2+w) for t in [f,r])
    gp=F(.50565)-F(.0172)*(y+K*e)
    mu=center(c,T,b*y); jp=slope(mu,y)
    out(y,B0,B1,B2,G0,E,cp,gp,mu,jp)
    if i+1<len(rows):
        gn,cn,jn=map(F,rows[i+1][:3])
        assert gp>gn and cp<cn and jp<jn
assert mu<F(.26) and cp<F(.68) and 1/(1-p*F(.68))<F(1.22)
out(F(.2495)-b*y-F(.414)*K)

"""Independent rational odd-lift and position-projection certificates for k16."""
import sympy as s
from math import comb
Q=s.Rational
T,z=s.symbols('T z')
def q(v): return Q(str(v))
def transformed(poly,lo,hi):
    p=s.Poly(poly,T); n=p.degree()
    out=0
    for (i,),c in p.terms(): out+=c*(q(lo)+q(hi)*z)**i*(1+z)**(n-i)
    return s.Poly(s.expand(out),z)
def positive_coeff(poly,lo,hi):
    cc=transformed(poly,lo,hi).all_coeffs()
    assert min(cc)>0, (lo,hi,[float(x) for x in reversed(cc)])
    return min(cc)

# R273 whole-low-space spectral polynomial and R275 discounted closure.
for di in range(16,27):
    d=Q(di);D=d+6;sg=16/(d+16);la=1+sg;m=1-sg
    A0=2*m/D-3/D**2;B0=m/D**2-2/D**3;c=Q(7,3)/D
    R=(d+15)/3;J=q(.029)*(d+32)
    FF=sg/16-A0*la+B0*(d+J+(d+q(3.04)+R)*sg)
    ww=Q(1,16)-A0+B0*(d+2-R*d/32);v0=1/D-c*la
    assert FF<0 and ww-v0*v0/(4*c)>0
    C=q(.254)**2+4*la
    assert R*R>C*(d+C/4)
    assert J*J>q(.254)**2*(d+q(3.04)+R)
    if di==16: continue
    D=d+3;sg=16/(d+12);la=1+sg;m=1-sg;A0=2*m/D;B0=m/D**2
    om=q(.23)*m*D;be=q(.81);rho=la-be;j=q(.027);ss=sg+j*la
    FF=sg/16-la*A0+B0*(la*(d+(d+25)*j)+ss*ss/q(.4))
    ww=Q(1,16)-A0+B0*(d+(4*ss-rho)/q(1.6))+be/D-be*rho/(4*om)
    cc2=B0**2*(2*d)*q(.875)*rho
    assert FF<-1/D**2 and ww>q(.005) and FF+cc2/(4*ww)<0
    # R275's small-k tangent comparison on the two v-regions.
    left=q(.6)+q(.92)/d-q(.649636)*D/(3*d)
    right=min(m*D*(Q(1,3)-q(.23))*(1-Q(1,3))**2,m*D*(q(.5)-q(.23))*(1-q(.5))**2)
    assert right>left
    assert (q(.649636)*D/d)**2/(4*q(.27)*m*D)<q(.049636)+q(1.028908)/d
print('R273 d16-26 and R275 d17-26 spectral/compression signs: PASS')
def lift(d,u0,sigma,eta,omega,delta=q(.00017),xi=0):
    d=q(d);u0=q(u0);sigma=q(sigma);eta=q(eta);omega=q(omega)
    D=d+3;m=1-sigma;B0=m/D**2;A0=2*m/D+eta
    K=(m*T-omega)*(1-T/D)**2-(eta+delta*(1+sigma/2))*T*T
    D2=Q(14,15)-delta*T*T/(q(.6)*u0*u0)
    H=K+delta*T*T*(q(.90)*T-q(1.452))/2
    Y=((u0-q(.254))**2/d+u0*u0/d**2-xi*u0*u0*T/q(.6))*T*T*D2-(u0*T/d+q(.4)*u0+q(.0635)*delta*T*T)**2
    P=(K+xi*T**3/q(.6)-q(.6))*T*D2+Y
    return D,m,A0,B0,K,D2,H,s.expand(Y),s.expand(P)

for d,u0,sg,eta,om,cut in [(18,'1.32','.565','.000915','2.2',58),(19,'1.20','.54','.000235','2.2',58),(20,'1.40','.54','.001','2.5',61)]:
    D,m,A0,B0,K,D2,H,Y,P=lift(d,u0,sg,eta,om)
    u0=q(u0);sg=q(sg);eta=q(eta);om=q(om);delta=q(.00017)
    small=m/D-4*om/D**2+B0*u0*u0-eta-delta*(1+sg/2+q(.254)**2/8+u0*u0/q(.6))
    assert small>0 and B0>delta/q(.6)
    assert D2.subs(T,cut)>0
    tail=s.Poly(s.expand((K-delta*T**3/q(.6)-delta*q(.254)**2*T*T/8).subs(T,z+cut)),z)
    assert min(tail.all_coeffs())>0
    ratio=2/q(.6)*(q(.8)/49+q(.48)/7+q(.16))+delta*cut*(2/(q(.6)*q(.45))+1/q(.45))
    assert ratio<1
    cuts=[7,20,58] if d<20 else [7,19,25,61]
    for label,poly in [('H',H),('Y',Y),('P',P)]:
        for lo,hi in zip(cuts,cuts[1:]):
            cc=transformed(poly,lo,hi)
            if min(cc.all_coeffs())>0: continue
            # R278 second row permits one negative linear coefficient.
            assert d==19 and label=='P' and lo==20
            assert cc.nth(0)>0 and cc.nth(2)>0 and cc.nth(1)**2<4*cc.nth(0)*cc.nth(2)
            assert all(cc.nth(i)>0 for i in range(3,cc.degree()+1))
    print('R278/R281 pointwise polynomials d=',d,'PASS')

def closure(d,sg,A0,B0,D,om,beta,Cstar,j,alpha,center=25):
    d=q(d);sg=q(sg);la=1+sg;beta=q(beta);j=q(j);alpha=q(alpha);om=q(om)
    rho=la-beta;ss=sg+la*j
    FF=sg/16-la*A0+B0*(la*(d+(d+q(center))*j)+ss*ss/alpha)
    cc2=B0**2*q(Cstar)*(beta+q(.065))*rho
    ww=Q(1,16)-A0+B0*(d+(4*ss-rho)/(4*alpha))+beta/D-beta*rho/(4*om)
    assert FF<0 and ww>0 and FF+cc2/(4*ww)<0
    return FF,cc2,ww
closure(16,'.58',2*q(.42)/19,q(.42)/19**2,Q(19),'2.1','.876',30,'.02905','.4','20.25')
for d,u0,sg,eta,om,be,Cstar in [(18,'1.32','.565','.000915','2.2','.865',33),(19,'1.20','.54','.000235','2.2','.81',34),(20,'1.40','.54','.001','2.5','.81',35)]:
    D,m,A0,B0,*_=lift(d,u0,sg,eta,om)
    closure(d,sg,A0,B0,D,om,be,Cstar,'.0261','.4')
print('R274/R278/R281 spectral closures: PASS')

# Correct the missing u0^2 in R282's xi debit and test its actual signs.
D,m,A0,B0,K,D2,H,Y,P=lift(21,'1.375','.546','.0028','2.40',q(.00038),q(.000125))
delta=q(.00038);xi=q(.000125);sg=q(.546);u0=q(1.375);om=q(2.40)
assert m/D-4*om/D**2+B0*u0*u0-q(.0028)-delta*(1+sg/2+q(.254)**2/8)>0
assert B0>(delta-xi)/q(.6)
K0=K-delta*q(.254)**2*T*T/8
assert min(s.Poly(s.expand((K0-(delta-xi)*T**3/q(.6)).subs(T,z+110)),z).all_coeffs())>0
positive_coeff(H,8,20)
hp=s.Poly(s.expand(H.subs(T,z+20)),z)
assert hp.nth(0)>0 and hp.nth(2)>0 and hp.nth(3)>0 and hp.nth(1)**2<4*hp.nth(0)*hp.nth(2)
for lo,hi in [(7,47),(47,110)]:
    assert 2/q(.6)*(q(.8)/lo**2+q(.48)/lo+q(.16))+delta*hi*(2/(q(.6)*q(.45))+1/q(.45))<1
for r2 in [0,1]:
    tail=K0-q(5.5)+(q(.90)*u0*u0*T-(delta-xi)*T**3/q(.6))*r2
    assert min(s.Poly(s.expand(tail.subs(T,z+47)),z).all_coeffs())>0
assert D2.subs(T,47)>q(.193)
for label,poly in [('Y_corrected',Y),('P_corrected',P)]:
    for lo,hi in [(8,20),(20,47)]:
        cc=transformed(poly,lo,hi)
        print('R282',label,lo,hi,'minimum transformed coefficient',float(min(cc.all_coeffs())))
        assert min(cc.all_coeffs())>0
print('R282 corrected debit: PASS')
closure(21,'.546',A0,B0,D,'2.40','.81',37,'.0261',q(.4)-q(.000125)/B0)
print('R282 spectral closure unchanged: PASS')

# Direct over-rotated lift R283/R288 (independent of R278/R282).
for d,u0 in [(21,'1.375'),(22,'1.35'),(23,'1.33'),(24,'1.31'),(25,'1.34'),(26,'1.327')]:
    d=Q(d);u0=q(u0);sg=q(.80)-q(.01)*d;la=1+sg;m=1-sg;D=(d+27)/2
    eta=q(.0072);xi=q(.0002);om=q(2.33);rr=q(1.008)
    A0=2*m/D+eta;B0=m/D**2;alpha=q(.4)-xi/B0
    v=s.symbols('v')
    pol=(m*T-om)*(1-T/D)**2-eta*T*T+xi*T*T*(T-v)/q(.6)+T*v*(1-q(.254)/u0)**2/d-(q(.6)+q(.4)*v/d)**2/q(.6)
    atlow=s.Poly(s.expand(pol.subs({v:u0*u0,T:9+z})),z)
    a=[atlow.nth(i) for i in range(4)]
    assert a[0]>0 and a[1]>0 and a[3]>0 and 4*a[1]*a[3]-a[2]**2>0
    assert -eta+(1-q(.254)/u0)**2/d-(q(.6)/9+q(.4)/d)**2/q(.6)>0
    small=m/9+min((u0-q(.254))**2/(9*d),eta)-A0+B0*u0*u0-om*(Q(1,9)-1/D)**2
    assert small>0
    beta=q(.81);rho=la-beta;j=q(.0261);ss=sg+la*j
    FF=rr*rr*sg/16-la*A0+B0*(la*(d+(d+25)*j)+ss*ss/alpha)
    cc2=B0**2*(d+17)*(beta+q(.065))*rho
    ww=rr*rr/16-A0+B0*(d+(4*ss-rho)/(4*alpha))+beta/D-beta*rho/(4*om)
    assert FF<0 and ww>0 and FF+cc2/(4*ww)<0
    print('R283/R288 d=',d,'pointwise and spectral PASS; discriminant margin',float(-FF-cc2/(4*ww)))

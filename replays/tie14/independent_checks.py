"""Independent reconstructions from V241/V242, S99r, S99e and S99g prose.
No archived certificate code is imported. Rational signs are proofs of the
displayed scalar claims, conditional on their geometric reductions.
"""
from fractions import Fraction as Q
from math import isqrt, comb
import sympy as s
def q(x): return Q(str(x))
def sqrtlo(x): return Q(isqrt(x.numerator*10**30//x.denominator),10**15)
def sqrthi(x): return sqrtlo(x)+Q(1,10**15)
def rootlo(D,d=16): return (sqrtlo(q('.2714')**2+4*d*(1+D))-q('.2714'))/(2*d)
def assertpos(name,v):
    assert v>0,(name,v)
    print(name, str(v), float(v))
assertpos('V241 D=.158 contradiction',q('.01554')*q('.158')-q('.379')*(q('.26711')-rootlo(q('.158'))))
assertpos('V241 Lambda=.00330 at D=.120',q('.7608')*q('.0033')+q('.01554')*q('.120')-q('.379')*(q('.26711')-rootlo(q('.120'))))
assertpos('V241 Gamma=.00761 at D=.1355',q('.1795')*q('.00761')+q('.01554')*q('.1355')-q('.379')*(q('.26711')-rootlo(q('.1355'))))
k=q('2.019'); J=q('.11275')*k+q('.054')*q('.1865')
assertpos('centering charge below .013',q('.013')-Q(8,3)*q('.85')*J**2/k*q('.188'))
assertpos('central p ceiling',q('1.348')**2-q('1.508'))
assertpos('negative physical L lower',q('.357')**2-q('1.158')+q('1.04'))
assertpos('negative region p upper',q('.94')**2-(q('1.158')-q('.28')))
assertpos('complement p upper',q('1.54')**2-q('2.358'))
assertpos('tail radial R',q('.17')-q('.37')*Q(4,27)*Q(10,7)**3)

# Reconstruct S99e and S99g common physical cubic, with radical endpoints.
p,b=q('.2714'),q('.26824')
def controls(d,K,a0,j,sig,Y,c,g,eta,ratio):
    K,a0,j,sig,Y,c,g,eta,ratio=map(q,(K,a0,j,sig,Y,c,g,eta,ratio))
    m=1+1/sig; e=a0/(1/ratio-j)
    Q0=(1-p*p*g)*(1-p*c);h=b*c*g
    den=Q0*eta-h*m*p*p*(Y/g)**2
    yl=(sqrtlo(1+4*d*(1+K)/(b*b))-1)/(2*d)
    yu=(sqrthi(1+4*d*(1+K)/(b*b))-1)/(2*d)
    def u(l):return m*p*p*(a0+j*l-Q0*l-h*(1-p*p*l))/den
    def f(l):return g/yu-p*p*l-u(l)
    def H(l):return (1/yl-b*b*(1+d*g))*(a0+j*l-g+g*p*p*l+(2*yu-g)*u(l))
    assert den>0 and min(u(0),u(e),f(0),f(e),H(0),H(e))>0
    assert max(u(0),p*p*e+u(e))<q('.163')
    vals=[K*f(0)**2-H(0),K*f(0)*f(e)-(H(0)+H(e))/2,K*f(e)**2-H(e)]
    assert all(v>0 for v in vals), vals
    print('cubic',d,float(K),*[float(v) for v in vals])
for K,Y,c,g,eta in [('.260','.854','.98','.4875','.938'),('.227','.802','.685','.490','.948'),('.221','.792','.62','.491','.950')]:
    controls(26,K,'.543','.216','.588',Y,c,g,eta,'.93')
for K,a0,j,Y,c,g,eta in [('.300','.548','.196','.870','.90','.487','.937'),('.268','.548','.196','.831','.71','.4895','.943'),('.246','.540','.170','.820','.66','.490','.945'),('.241','.540','.170','.814','.64','.4905','.946'),('.239','.540','.170','.812','.63','.491','.946')]:
    controls(25,K,a0,j,'.588',Y,c,g,eta,'.90')

def R(x):return s.Rational(str(x))
x,y=s.symbols('x y')
def bern1(expr,z,lo,hi):
    P=s.Poly(s.expand(expr.subs(z,lo+(hi-lo)*z)),z);d=P.degree()
    return [sum(P.nth(j)*s.binomial(i,j)/s.binomial(d,j) for j in range(i+1)) for i in range(d+1)]
p,b,g,c,eta,Y=map(R,['.2714','.26824','.491','.63','.946','.812'])
Q0=(1-p*p*g)*(1-p*c);h=b*c*g;m=1+1/R('.588')
u=m*p*p*(R('.54')+R('.17')*x-Q0*x-h*(1-p*p*x))/(Q0*eta-h*m*p*p*(Y/g)**2)
K=R('.239')-R('.066')*x;yu=R('.81018')-R('.02209')*x;zl=R('1.23430')+R('.03366')*x;zu=R('1.23431')+R('.03442')*x
P=K*(g*zl-p*p*x-u)**2-(zu-b*b*(1+25*g))*(R('.54')+R('.17')*x-g+g*p*p*x+(2*yu-g)*u)
cs=bern1(P,x,0,R('.53'));assert min(cs)>0
print('S99g moving cubic',*[float(v) for v in cs])
cs=bern1(R('.25785')-b*yu-(R('.11901')+R('.17420')*x)*K,x,0,R('.53'))
assert min(cs)>R('.00055');print('S99g final separation',float(min(cs)))

# S99r tail: direct polynomial expansion, independent of interpolation code.
ss,pp=x,y;r=ss+R('.25');r1=ss+R('.274');mm=R('2.873')-R('1.96')*ss**2/r1**2
dd=1+ss*(R('1.158')-pp**2);rt=(dd+4*ss)/4;tt=R('.3446')*pp+R('.0665')
v=(R('5.955')-R('.233')/pp)*(ss*(1-pp**2*ss**2/r**2))**2+pp**4*(R('4.764')-R('.236')/pp-R('.68')*ss*dd)-R('.013')*pp**2
v-=R('1.074')*ss*rt+R('.090')*pp*dd*ss/tt
v-=(R('1.200')*pp**4*dd*ss**7/r**6+R('2.519')*pp**2*mm*ss*rt+pp**6*mm**2*ss**2)/R('4.6')
P=s.Poly(s.cancel(pp*v*tt*r**6*r1**4),ss,pp)
assert P.degree(0)<=14 and P.degree(1)<=10,P.degree_list()
print("direct reduced polynomial degrees",P.degree_list(),"elevated Bernstein degrees",(14,10))
P=s.Poly(s.expand(P.as_expr().subs({ss:s.Rational(5,6)*ss,pp:R('.357')+R('.643')*pp})),ss,pp)
cs=[sum(v*s.binomial(i,a)/s.binomial(14,a)*s.binomial(j,b)/s.binomial(10,b) for (a,b),v in P.terms() if a<=i and b<=j) for i in range(15) for j in range(11)]
assert min(cs)>0;print('independent tail degrees',P.degree_list(),'minimum',min(cs),float(min(cs)))

# G275: the small-D exclusion script only checks its radial comparison.
# Independently reconstruct both final pressure passes, including the narrow bootstrap.
l,U=q('.26824'),q('.2714')
for P in [U,q('.2685')]:
    F,G,ell,hs,d0=map(q,['.09473','.1687','.286','.118','.1359'])
    u,aa,A,ga,nu,mm,t,C,om=map(q,['.426','.35','.277','.022','.29','.959','.968','2.686','4.998'])
    Bp=q('.237')*P;Bm=q('.235')*l;N=1-u*(1-ell);nm=1-u
    j=2*N*N-max((2*N-1-aa*mm*mm)**2,(2*nm-1-aa*t*t)**2)/q('1.66')
    xi=P*F/(u*(1-Bp));r=C/(4*om*A);K=1+aa-r-u
    h=P*q('.60')/(4*om*A)+P*P*hs/xi;z=(h+P*nu*N)**2/(4*r)
    M=A*(1+q('.90')*q('.00055'))+ga*q('.00055')/(l*l)
    J=(1-u*(2-ell)-r)*Bm+A*P*P*(om*N*N-1-q('.90'))+t*h+z+P*P*G/xi-ga
    al=(1-r)*Bm*mm*mm+A*l*l*(om*j-q('1.65'))+2*z-aa*P*q('.010')-ga*q('2.9')*t*t
    be=2*r*Bp*t+2*h+P*nu*(2*N-1)+2*ga*q('1.9')*t
    ep=r*(2-Bp)-aa*P*q('1.30')-ga*q('.90')
    assertpos('G275 reflected discriminant '+str(P),al-be*be/(4*ep))
    g,w,sg,v0=map(q,['.49','.657','.660','.09'])
    Y=q('.237')/l;yy=q('.235')/P
    H0=l*g*w*(1+v0/Y)**2-(Y-g)*(w*P-P*P*yy)*v0*v0/(q('.120')*yy*yy)
    q1=1-P*P*(g+2*v0)-w*P
    q2=q1-2*P*P*(Y-g)-w*P**3*(Y+v0)**2/(sg*g)
    AD=xi/d0*(M-K*H0+aa*aa*(1+P*P/8)/(4*K*q2));AL=xi/d0*(J-K*q1)
    assert AL>0
    cap=q('.16224') if P==U else q('.15900')
    assertpos('G275 final cap '+str(P),cap-AD-q('.373')*AL)
assertpos('G275 pressure bootstrap',q('.2685')*q('.96124')-(q('.237')+q('.16224')*q('.130')))
assertpos('G275 final contradiction',(q('.25785')-q('.237'))/q('.130')-q('.159'))

# V230 row III: compute the complete reflection comparison from its displayed formulas.
A,u,C,om,ell,lratio,F,G,d0,hs,Bm,Bp,t,hc=map(q,['.288','.294','3.26','6','.277','.835','.0987','.169','.1371','.130','.050','.0576','.975','.647'])
N=1-u*(1-ell);j=2*N*N-(2*N-1)**2/q('1.66');xi=U*F/(u*(1-Bp));r=C/(4*om*A)
h=U*hc/(4*om*A)+U*U*hs/xi;z=(h+U*q('.42')*N)**2/(4*r);k0=1-u*(2-ell)
ga=q('.034');rho=q('.85');tau=q('.93');dt=q('.0008')
M=A+(A*tau+ga/(l*l))*dt
J=(k0-r)*Bp+A*U*U*(om*N*N-1-tau)+U*U*G/xi+h*t+z-ga
al=(1-r)*Bm*q('.926')**2+A*l*l*(om*j-q('1.67'))+2*z-ga*(2+rho)*t*t
be=2*r*Bp*t+2*h+U*q('.42')*(2*N-1)+2*ga*(1+rho)*t;ep=r*(2-Bp)-ga*rho
assertpos('V230 III square',al-be*be/(4*ep));assertpos('V230 III T coefficient',-(r+u-1+lratio*J));assertpos('V230 III final cap',q('.204')-xi*M/d0)
print('V230 III actual upper',float(xi*M/d0))

# V241 frame constants: independently verify every scalar step used in the matrix transfer.
a0,n0,mp,sv,Mp,X,cc,q0,tm,tp=map(q,['.248','.230','.483','.88','1.83','1.934','.083','.00165','.0665','.0725'])
assertpos('frame lower M',q('1.004')/(2+tp+q('.0033'))-mp)
rem=q('5.673')-q('3.08')-2*sqrthi(110*q('.0079'))
assertpos('coordinate moment seventh-power margin',rem**7-(q('6.02')*q('.0079'))**6*2110000*(1/q('.322')-1)**2)
assertpos('reciprocal covariance c fourth-power margin',cc**4-q0*q0*3*q('5.673'))
assertpos('zeta quadratic',q('.057')**2-q0*(3-(1+q('.057'))**2))
assertpos('norm cap squared',q('2.21')**2-((1+2*q('.057'))*X*X+q('.0079')/(a0*a0))/sv)
kap,hh,delta=map(q,['1.258','.798','.032'])
AA=hh*hh+2*kap*delta+delta*delta;DD=AA*a0*a0+(2*delta-AA*tp)*a0/q('.54')
assertpos('shift condition',2*delta-AA*tp)
assertpos('shifted norm squared',q('.98')**2-AA/sv*(1+cc*cc/(sv*DD)))
dh=(1/sv-q('.981'))/(2*sqrtlo(q('.981')/sv))
xc=sqrtlo(mp/(a0/q('.54')-2*mp*a0*a0));ratio=q('.54')/(a0*xc)
sector=(Mp-mp)/(2*sqrtlo(mp*Mp))*dh+cc*ratio*sqrthi(1+dh*dh)
assertpos('sector .218 margin',q('.218')-sector)
assertpos('projected pairing .10 margin',q('.10')-2*q('.218')**2)
z=s.symbols('z');poly=R('.46646')-R('.08042')*z+R('.08319')*z*z-R('.006413')*z**3+R('.00459')*z**4
dp=s.diff(poly,z);ddp=s.diff(dp,z)
ddmin=ddp.subs(z,R('.038478')/(2*R('.05508')))
assert ddmin>R('.15')
lb=poly.subs(z,R('.5'))-dp.subs(z,R('.5'))**2/(2*R('.15'))
assert lb>1/R('2.25');print('inverse accretivity lower',float(lb))
assertpos('odd gap',q('1.682')-q('.2714')**2*q('.00761')/(q('.682')**2*q('.88'))-q('1.680'))
b2=q('.2714')**2
# C/w_* satisfies (1-b²/4) t²-2t-1<=0 for t=sqrt(C/w_*).
ct=(1+sqrthi(2-b2/4))/(1-b2/4)
assertpos('coordinate drift C/w* cap',q('6.02')-ct*ct)
prod=q(1)
for i in range(1,9):
    prod*=q(2*i-1)/(1-b2/(4*(2*i-1)))
    if i in [2,4,8]:
        cap={2:q('3.08'),4:q(110),8:q(2110000)}[i]
        assertpos('coordinate moment '+str(2*i),cap-prod)
term=q(1);fs=q(1);tt=q('1.44')**2
for j in range(1,11):
    term*=tt/(2*j+1);fs+=term
term*=tt/23;fs+=2*term
width=q('.230')*(1+(tt-q('.26824')/q('.54'))*fs)+3*q('.2714')**2/(16*tt)*(fs-1)**2
assertpos('directional width 1.44 contradiction',1-width)
v=q('.230');rad=4*v*(1-v)+q('.2714')**2*v*v
flo=(sqrtlo(rad)+q('.2714')*v)/2;fup=(sqrthi(rad)+q('.2714')*v)/2
Ev=q('.26824')*(v-q('.26711')*fup)**2/(fup*(1-q('.248')*flo))
assertpos('normal cap .230 contradiction',Ev-q('.00761'))
assertpos('covariance floor .88',1-(1-q('.26824')/q('.54'))*v-q('.88'))

# All metric feedback rows preceding the physical cubics in S99d/e/g.
def metric(name, params):
    D0,A,Y,ci,gi,etai,v,c,g0,g,eta,a,j,sig,ratio=map(q,params.split())
    p,b=q('.2714'),q('.26824');ee=a/(1/ratio-j);Ep=1-p*ci
    Hp=p*p*ee*D0;Xp=p*A+Hp;R0=a*p*p*D0/(etai*Ep)
    G0=R0+(1-(Ep-j)/(etai*Ep))*Hp
    assert Ep>0 and 1-(Ep-j)/(etai*Ep)>0
    rad=4*v*(1-v)+p*p*v*v
    fl=(sqrtlo(rad)+p*v)/2;fu=(sqrthi(rad)+p*v)/2
    Ev=b*(v-A*fu)**2/(fu*(1-q('.14')*fl))
    Cmax=max(gi*b/(1-v+b*gi*b)+R0/(gi*b)*(1/sig+1/Ep),fu/(1-v+b*fu)+R0/fl*(1/sig+1/Ep))
    gap0=1/(2+Xp/(1-p*c))-g0
    n0=b*b/(q('1.019')*(2+Xp)**2);n1=n0*(1+2*n0)**2
    def floor(V):return (1+(1-Xp)*V)/(2+Xp)-q('.085')*V*V/b
    gap1=min(floor(n1/(1-n1)),floor(q('.62')))-g
    gap2=(1-p*A)**2*(1+g0*b*b)**2-eta
    vals=[Ev-G0,c-Cmax,gap0,gap1,gap2]
    assert min(vals)>0,(name,[float(v) for v in vals])
    print('metric feedback',name,*[float(v) for v in vals])
for name,params in [
('S99d-1','.423 .204 .760 1.34 .445 .925 .370 1.10 .470 .489 .950 .560 .191 .500 .93'),
('S99d-2','.423 .225 .840 1.34 .445 .925 .380 .99 .470 .488 .940 .548 .193 .588 .93'),
('S99d-3','.240 .2095 .782 .99 .470 .940 .270 .66 .477 .491 .950 .548 .193 .588 .93'),
('S99e-1','.423 .229 .854 1.34 .445 .925 .380 .98 .470 .4875 .938 .543 .216 .588 .93'),
('S99e-2','.260 .2151 .802 .98 .470 .938 .286 .685 .477 .490 .948 .543 .216 .588 .93'),
('S99e-3','.227 .2122 .792 .685 .477 .948 .255 .62 .479 .491 .950 .543 .216 .588 .93'),
('S99g-1','.424 .2333 .870 1.18 .46 .923 .38 .90 .470 .487 .937 .548 .196 .588 .90'),
('S99g-2','.300 .2228 .831 .90 .470 .937 .30 .71 .475 .4895 .943 .548 .196 .588 .90'),
('S99g-3','.268 .220 .820 .71 .475 .943 .276 .66 .478 .490 .945 .540 .170 .588 .90'),
('S99g-4','.246 .218 .814 .66 .478 .945 .264 .64 .479 .4905 .946 .540 .170 .588 .90'),
('S99g-5','.241 .21751 .812 .64 .479 .946 .255 .63 .479 .491 .946 .540 .170 .588 .90')]:
    metric(name,params)

# All half-reflected small-defect prices which join the interior certificates.
def halfprice(name,params):
    C,om,Bm,Bp,F,G,d0,hs,t,N,mm,nu,ga,ADcap,ALcap=map(q,params.split())
    l,U=q('.26824'),q('.2714');A=C/(2*om);r=q('.5');rho=q('.90');tau=q('.90');Delta=q('.00055');FT=q('1.65')
    xi=2*U*F/(1-Bp);j=2*N*N-(2*N-1)**2/q('1.66')
    h=U*q('.64')/(4*om*A)+U*U*hs/xi;z=(h+U*nu*N)**2/(4*r)
    M=A+(A*tau+ga/(l*l))*Delta
    J=(N-1)*Bm+A*U*U*(om*N*N-1-tau)+U*U*G/xi+h*t+z-ga
    al=(1-r)*Bm*mm*mm+A*l*l*(om*j-FT)+2*z-ga*(2+rho)*t*t
    be=2*r*Bp*t+2*h+U*nu*(2*N-1)+2*ga*(1+rho)*t;ep=r*(2-Bp)-ga*rho
    assert al-be*be/(4*ep)>0 and om*j>FT and om*N*N>1+tau
    assert xi*M/d0<ADcap and xi*J/d0<ALcap,(name,float(xi*M/d0),float(xi*J/d0))
    print('halfprice',name,float(al-be*be/(4*ep)),float(xi*M/d0),float(xi*J/d0))
for name,params in [
('G265','3.26 6 .052 .0591 .1033 .1701 .1362 .131 .974 .666 .94 .32 .024 .119005 .174197'),
('G268','2.687 5 .0576 .0598 .0965 .169 .1367 .131 .971 .643 .95 .30 .018 .10962 .17158'),
('G271','2.687 5 .0576 .0608 .0965 .169 .1366 .131 .971 .643 .95 .30 .018 .109816 .171695'),
('G272','2.687 5 .0576 .0622 .0965 .169 .1362 .131 .971 .643 .95 .30 .018 .110303 .172190'),
('G274','2.687 5 .0622 .0633 .095 .1686 .1361 .118 .971 .640 .95 .30 .018 .108796 .162674')]:
    halfprice(name,params)

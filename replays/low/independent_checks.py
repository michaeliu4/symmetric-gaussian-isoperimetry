"""Independent rational checks transcribed from T253, R254 and R139.
No supplied success output or numerical sampling is used for these signs.
"""
import sympy as s
from math import comb
Q=s.Rational
r,w,z=s.symbols('r w z')
def q(x): return Q(str(x))
def coeff(f,x): return s.Poly(s.expand(f),x)
def bern(f,x,n=None):
    p=coeff(f,x); n=n or p.degree()
    return [sum(p.nth(i)*Q(comb(j,i),comb(n,i)) for i in range(j+1)) for j in range(n+1)]
def positive_unit(f,x):
    b=bern(f,x)
    assert min(b)>0, (f,b)
    return min(b)

# T253: derive determinant from cleared entries, independently of its table.
c=Q(153,95); m=1+r*r; X=r**3+w; Y=m-X; f=r*(r-w)
d=3*c*m-2*r*r; l=(2+c)*m-4*r*r
A=c*m**3-9*f*f
B=-r*(l+2*r*r)*m*m+9*f*X
E=-(r*(l+2*r*r)+2*r*r)*m*m-9*f*Y
F=d*m**3-(1-w)*(l*m*m+9*X*X)
H=(d+8*r)*m**3-w*((l+4*r)*m*m+9*Y*Y)
J=-(l+2*r)*m*m+9*X*Y
det=s.expand(A*(F*H-w*(1-w)*J*J)-(1-w)*B*B*H-w*E*E*F+2*w*(1-w)*B*E*J)
det=s.cancel(Q(95**3,4)*det/m**6)
p0=(1+r*r)*(459+760*r+269*r*r)*(4437+4286*r*r-11484*r**4+4437*r**6)
p1=sum(v*r**i for i,v in enumerate([2316114,13415805,10546875,51660430,51692585,6482325,7010760,-5675395,-2004905,10654155,3580659]))
p2=sum(v*r**i for i,v in enumerate([2316114,4287825,-834030,18289970,104063900,7526565,37469755,4716370,-4432630,11191950,3580659]))
p3=(459+269*r*r)*sum(v*r**i for i,v in enumerate([4437,14535,-16072,-6080,121432,-6080,-16072,14535,4437]))
assert s.expand(det-((1-w)**3*p0+w*(1-w)**2*p1+w*w*(1-w)*p2+w**3*p3))==0
# P0 substitution, P1/P2 AM-GM, P3 reciprocal substitution.
p0last=4437+4286*r*r-11484*r**4+4437*r**6
assert s.expand(p0last.subs(r*r,z+Q(3,2))-(4437*z**3+Q(16965,2)*z*z-Q(865,4)*z+Q(15,8)))==0
assert Q(865,4)**2-4*Q(16965,2)*Q(15,8)<0
assert Q(16965,2)-4437*Q(3,2)>0
p1lower=p1-5675395*(Q(2,3)*r**6+Q(1,3)*r**9-r**7)-2004905*(Q(1,3)*r**6+Q(2,3)*r**9-r**8)
p2lower=p2-834030*((r+r**3)/2-r*r)-4432630*((r**7+r**9)/2-r**8)
assert min(coeff(p1lower,r).all_coeffs())>=0
assert min(coeff(p2lower,r).all_coeffs())>=0
v=s.symbols('v'); recip=115072+131439*v+159878*v*v+50031*v**3+4437*v**4
assert s.expand(r**4*recip.subs(v,r+1/r-2)-p3/(459+269*r*r)).cancel()==0
print('T253 determinant identity and four global nonnegative-r signs: PASS')

# R254 size face and translated cubic; z throughout [0,1].
g=q(.496); e=q(.0225)*(1+z); dz=q(.16)*(1+z)
gam=q(.555)+q(.086)*z+q(.051)*z*z
lam=q(.279)+q(.071)*z+q(.066)*z*z
rr=gam-g+q(1.504)*e; R=g+q(.525)*gam
face=s.expand(dz*((g-e)**2+R*rr)-(1-g)*rr)
shift=coeff(face.subs(z,w+Q(1,2)),w)
assert shift.nth(4)>0
quadratic=shift.nth(2)-abs(shift.nth(3))/2-abs(shift.nth(5))/8
assert quadratic>q(.00359)
assert shift.nth(1)**2-4*shift.nth(0)*quadratic<0
om=q(.092)+q(.155)*z
positive_unit(-(rr-2*om*(g-e)-R*om*om),z)
P=q(.090)+q(.098)*z; K=q(1.070)+q(.075)*z
positive_unit(K*(1-e*dz)-1-(q(.15)+P)**2,z)
for yy in [q(.75),q(1)]:
    positive_unit((P+q(.15)*(yy-g))*(P-q(.15)*yy*om)**2-(1-g)*K*q(.15)*om**2,z)
print('R254 size face, translated cubic and operator endpoint signs: PASS')

# R254 remaining shell faces: polynomial factors under all square roots.
B0=q(.091)+q(.100)*z; H0=q(.083)+q(.020)*z; G0=q(.122)+q(.166)*z
ii=g*g*q(.15)**2+(P+(1+g)*q(.15))*q(.15)*rr
Ns=ii+e*G0*G0
Vs=e*(1+B0*B0+q(.30)*B0)+Ns+q(.15)**2*(g+rr)
for f in [(q(.374)+q(.083)*z)**2-lam/2,
          (q(1.062)+q(.126)*z)**2-gam/q(.493),
          (q(.4)+q(.2)*z)**2-dz,
          (q(.217)+q(.088)*z)**2-Vs,
          (q(.102)+q(.059)*z)**2-Ns]:
    b=bern(f,z); assert min(b)>=0
Ms=G0*(q(.374)+q(.083)*z)*((q(1.062)+q(.126)*z)*(q(.4)+q(.2)*z)*(q(.217)+q(.088)*z)+q(.15)*(q(.102)+q(.059)*z))
def EE(ll): return s.expand(Ns+Ms+q(.30)*H0*gam+ll*(G0*G0/q(1.50)-q(.30)*H0-q(.375)*q(.15)**2))
lm=q(.12)-q(.06)*z
for ll in [0,lm]: positive_unit(q(.029)+q(.051)*z-EE(ll),z)
for ll in [lm,lam]: positive_unit((gam-q(.5))/2-EE(ll),z)
positive_unit(lam-q(.25071)-(gam-q(.5))/2,z)
Gminus=g-q(1.504)*e
positive_unit(Gminus*(Gminus-q(.029)-q(.051)*z)**2-2*lm*(Gminus-lm),z)
tz=q(.583)+q(.073)*z
positive_unit(tz*tz-gam/2*(1+q(.125)*(q(.764)+q(.048)*z)+q(.002)*tz)**2,z)
print('R254 shell square-root majorants and gamma/lambda/t faces: PASS')

# R253 c-face: check the affine-in-D upper bound and the rational
# lower bound independently over their whole enclosing rectangles.
DD=s.symbols('DD'); HZ=q(.68)+q(.10)*z; jz=q(.65)+q(.28)*z
qz=q(.516)+q(.185)*z; lb=q(.279)+q(.137)*z; mu=q(1.29)-q(.20)*z
Az=q(1.3055)*tz+q(.12375)*jz+q(.075)*lb+q(.01125)*(HZ+q(1.89))+q(.0013)
Z0=1+q(.0225)*dz*(2*HZ+jz)
Z1=q(.138)+q(.7432)*(DD-q(.16))+q(.0225)*dz*(q(.5)*HZ+jz)
Yu=Az+lb*Z0/2+q(.94)*Z1+lb*Az/q(1.88)+q(.15)*(qz+q(.15)*lb)*(1-q(.75)*DD)-q(.15)*q(.48)*mu*qz+mu*(q(.527)+q(.062)*z-tz+q(.021)*lb)
for dval in [0,q(.310)]:
    positive_unit((q(1.261)+q(.35)*z+q(.636)*(DD-q(.16))-Yu).subs(DD,dval),z)
num=(q(.4735)**2-q(.0214)*z)*DD-(q(.089)+q(.636)*(DD-q(.16))-q(.025)*z)*(q(.504)-q(.719)*DD)
for zv in [0,1]:
    pp=coeff(num.subs(z,zv),DD)
    assert pp.nth(2)>0 and pp.nth(1)**2-4*pp.nth(2)*pp.nth(0)<0
positive_unit((1-q(2.07)*e*dz)*(1+z)-q(.992)-q(.947)*z,z)
print('R253 c-face upper/lower bounds: PASS')

# G303 entry to the terminal lambda interval; all constants are rational.
g3=q(.4968); Gmax=q(.183); gammax=q(.555); lammax=q(.279)
constant=q(.25)-g3/2+(q(.2484)+1-g3)*q(.0225)+q(.00631)+2*q(.0225)*q(.5488)*gammax+lammax*Gmax*Gmax/q(1.68)+q(.374)*Gmax*q(.15)*q(.111)
sqrtprice=q(.374)*Gmax*q(.232)*q(1.496)
assert constant+sqrtprice**2/(4*q(.4458))<q(.046)
gm=q(.462978); aa=q(.25)*(1-q(.00314))-q(.046)
assert (aa+gm/2)**2-q(.26)*(1-q(.13)/gm)>0
assert aa+gm/2-q(.0338)/gm**2>0
kap=q(1.004); beta=q(.0225)
mu4=3*kap/(1-beta/12)
assert mu4-1<q(2.018)
assert (5*kap/(1-beta/20)-2)*mu4+1<q(10.14)
assert q(2.018)*(2+q(1.045)*beta)<q(2.03)**2
assert q(2.018)/(8*g3*g3)<q(1.02)**2
assert (1-g3)*q(1.006)**3*q(1.09)**2*(q(.177)+q(1.17)*q(.093))**2/g3<q(.11)
print('G303 lambda>.13, weak moments, and HS debit coefficient: PASS')

# R139 first global inverse-branch polynomial in y in [0,1].
yy=z; T0=yy+yy**3/3+yy**5/5+yy**7/7
mu=Q(2,21); nu=Q(55,189); omega=Q(15572,280665)
poly=s.cancel(((1-yy**2)*(1-2*mu*yy+3*nu*yy**2-4*omega*yy**3)-1+2*mu*T0+q(.32)*T0*T0)/yy**2)
b=bern(poly,yy,12)
assert min(b)==Q(122593,7940625)
print('R139 inverse-branch polynomial minimum:',min(b))

# Bounds used for global integrated Gauss price and positive-pressure ranks.
assert 2*q(.62)**2-q(.62)>Q(4,27)
assert Q(1,45)<q(.15)**2<Q(1,44)
assert Q(1,70)<q(.12)**2<Q(1,69)
print('Gauss .62 price, and exact k>=45 / k>=70 thresholds: PASS')

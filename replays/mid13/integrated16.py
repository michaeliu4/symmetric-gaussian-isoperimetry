"""Independent R192–194 integrated scalar controls, not old numeric aliases."""
from fractions import Fraction as F
from math import isqrt,factorial,comb
def q(x):return F(str(x))
def rt(x,up=True):
 den=10**30;return F(isqrt(x.numerator*den*den//x.denominator)+int(up),den)
P=q('.25342');l=q('.25083')
def moment(n,rate,upper=True):
 if n>=2:return (n-1)*moment(n-2,rate,upper)/(2*rate)
 if n==1:return 1/(2*rate)
 pi=q('3.14159265358980') if upper else q('3.14159265358979')
 return rt(pi/rate,upper)/2
def gauss_poly(terms,rate):return sum(c*moment(n,rate,c>=0) for n,c in terms)
G=gauss_poly([(2,q('.5')),(3,-q('.125')),(4,q('.015625'))],q('1.935')/2)
FF=gauss_poly([(3,q(1)/3),(4,-q('.25')/3),(5,q('.25')**2/6)],q('1.935')/2)
assert G<q('.1774') and FF<q('.1294')
x=q('.25');expo=-q('1.33')*q('.254')+q('.25')*x+q('.935')*q('3.323')*x/(3+q('4.063')*x)
FL=q('.935')/(6*(1+q('.998')*x)**2)*sum(expo**i/factorial(i) for i in range(4))
assert FL>q('.09195') and FL+l*q('.16861')>q('.134')
assert -2*q('.998')/(1+q('.998')/4)+q('.25')+q('.935')*q('3.323')/3<0
assert q('.254')*(rt(q(1)/3)+q('.254')*q(2)/3+rt(q(2))*q(2)/3+q('.254')*q(2)/3)<q('.473')
assert q('.812')/3+2*q('.25')/27<q('.019')*16

A=q('.35');C=q('1.915')/(q('12.8')*A);h=q('.222')/(q('12.8')*A);B=q('.0635')
bracket=h+P*P*A*(q('6.4')/q('1.6825')-1)+B*(1-C/2)+(h+q('.38')*P+C*B)**2/(4*C*(1-B/2))
assert bracket<q('.19006') and A/(1-C)<q('.612') and bracket/(1-C)<q('.332')
assert A/(1-C-q('.9')*bracket)<q('.88')
VA=(1+q('1.523')*q('.254')**2*q('2.90')*q('.90'))/(q('.477')-q('1.523')*q('.254')**2*q('1.244'))
assert VA<q('3.557') and VA+q('.254')**2*q('.90')<q('3.62')
j=(q('1.915')+q('.222')*q('1.883'))*(2/q('1.6825')+q('.38')**2/(q('.935')*q('1.915')))
assert j<q('1.722')**2
assert rt(q('2.334')*q('.88')/q('3.2'))+q('.0485')*q('.88')<q('.845')
assert 1+q('.254')*rt(q('.90')*j)<q('1.42')
fd=q('.254')*(q('.130')/q('.935')*q('.88')+q('.254')*(q('.178')*q('.90')+q('.196')*q('1.883'))*q('.88'))/q('.134')
ft=q('.254')*(q('.130')/q('.935')*q('1.42')+q('.254')*(q('.178')*q('.90')+q('.196')*q('1.883')))/q('.134')
assert fd<q('.457') and ft<q('.630')
assert q('.214')*(1+q('8.015')*q('.457'))<1 and q('.115')*(q('3.62')+q('8.015')*q('.630'))<1
print('R192 F/G/F_lower/Dprime/displacements',*[float(v) for v in [FF,G,FL,FL+l*q('.16861'),fd,ft]])

# R193/R194: same R266 reflection, r0=.386 and c=.73 on all four arms.
mu,zeta,kappa=map(q,['.3764','.371','.5035']);AA=1+mu*(1-zeta);J=q('3.16');c1,c2,c3=map(q,['.00146','.00054','.00030']);tau=q('.73')*P
tailcoef=mu*mu*kappa*kappa*((J*J*c1+2*J*c2+c3)/4+tau*P*P*(J*c1+c2))*q('3.78')/q('.0625')
assert tailcoef<q('.0101') and tailcoef/q('.870')<q('.01160')
pure=mu*mu*tau/2*((1-zeta)**2+kappa*kappa*J+zeta*zeta*(1-zeta)**2/(kappa*kappa-zeta*zeta))
assert pure<q('.021843') and AA*AA-1>q('.52956')
z0=2*AA*mu*zeta-mu*mu*(2*(1-2*zeta+kappa)**2+kappa*kappa*J)
z1=-4*mu*mu*(1-2*zeta+kappa)*(2*zeta-kappa)
z2=mu*mu*(zeta*zeta+kappa*kappa-2*(2*zeta-kappa)**2)
assert z2>0 and z1*z1-4*z0*z2<0
r0=q('.386');D=1+r0;tt=1-kappa
for ylo,yhi,young,mcap in [('.50','.78','.079','.02574'),('.78','.90','.105','.02183'),('.90','.932','.113','.02016'),('.932','.98614','.127','.01971')]:
 ylo,yhi,young,mcap=map(q,[ylo,yhi,young,mcap]);a=P*yhi;B=P*P*yhi
 m=pure+mu*(kappa-zeta)*P*(q('.86')-q('.25')*ylo)-AA*mu*zeta*q('.0625')*ylo
 assert m<mcap
 DW=tt*(tau*D+q('.03452')*r0)+kappa*B*D
 qs=[]
 for Ga,X in [(q(0),q(0)),(tau*D,q(0)),(tau*D,tau*D)]:
  Y=tau*(D-Ga);V=q('1.018')*(D-Ga)/q('.477')
  U1=(4*tt*kappa*a)**2*(Ga-X)+4*kappa**4*a**4*V;U2=q('2.5')*Y+P*P*X/4
  qs.append(tt*tt*(q('1.5')*Y+X)+2*tt*kappa*B*X+2*kappa*kappa*a*a*(Ga-X)+(U1/young+young*U2)/2)
 cost=(mu*DW+mcap+rt(mu*mu*max(qs)+2*mu*mcap*DW+mcap*mcap))/2
 assert cost<q('.13024')
 print('R193 reflection',float(ylo),float(max(qs)),float(DW),float(cost))
assert q('.52956')-q('.01160')-q('.13024')>q('.386')
assert q('.52956')-q('.13024')>q('.3993') and q('.3993')-q('.0101')/q('.390')>q('.37')
g=q('.486');eta=q('.929');ell=q('.870');r=q('.386')*ell
n=(1-P*P*g)*(1-q('.73')*P);den=q('.73')*q('.25')*g
coef=-n*eta/den+(2*P*P*q('.98614')**2+q('1.318')/16)/q('.477')**2
value=(1-n*ell)/den+coef*r
assert coef<0 and value<q('1.059') and q('1.059')+q('.0646')*q('.90')<1/q('.88')
print('R193 high ratio bound',float(value),'tail coefficient',float(tailcoef))

import sympy as S
z,r,gamma=S.symbols('z r gamma');Q=S.Rational
def bern(poly,x,lo,hi):
 p=S.Poly(poly.subs(x,lo+(hi-lo)*x),x);n=p.degree()
 return min(sum(p.nth(j)*Q(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1))
def check01(poly,x,lo=Q(0),hi=Q(1),depth=0):
 m=bern(poly,x,lo,hi)
 if m>=0:return m
 assert depth<10
 mid=(lo+hi)/2;return min(check01(poly,x,lo,mid,depth+1),check01(poly,x,mid,hi,depth+1))
# R192 Gaussian remainder and R193 weighted denominator constants.
bb=Q('.4472')*(z+2);aa=Q('1.39')
rem=S.Poly(Q('.196')*aa**3*bb*(aa+bb)**2-Q('.627')*(z+1)*(2*aa+bb),z)
assert rem.nth(3)>0 and rem.nth(2)>0 and 4*rem.nth(0)*rem.nth(2)>rem.nth(1)**2
vbar=1/Q('.477')+Q('.740')*(Q('1.228')-Q('.390'));assert vbar<Q('2.717')
check01(Q('10.60')*Q('.477')*z*z-(2*z-Q('.477'))*(2*z*z+Q('1.318')),z,Q('.5'),Q(1))
ell=Q('.390');V=Q('2.717');hh=ell+Q('.646')*r
JJ=Q('1.116')*2/Q('1.6825')*(Q('1.915')*(1-r*r)-Q('3.2')*gamma+Q('.222')*hh)+(1+1/Q('.116'))*Q('.38')**2/Q('.935')*r*r
CC=Q('1.963')*V+Q('.740')*hh+Q('2.033')*gamma
gap=(1-Q('.0646')*ell)**2-Q('1.287')*(Q('.929')*Q('.2401')*ell*CC+Q('.071')*V*gamma+Q('.0646')*ell/Q('.287')*JJ)
lower=Q('.0208')-Q('.0751')*r+Q('.1191')*r*r+Q('.0037')*gamma
assert all(c>=0 for c in S.Poly(S.expand(gap-lower),r,gamma).coeffs())
assert Q('.0208')-Q('.0751')**2/(4*Q('.1191'))>0
assert Q('.929')*Q('.2401')*Q('1.963')*(1/Q('.477')+Q('.740')*(Q('1.228')-2*Q('.390')))-Q('.071')*Q('.740')*Q('.62')>0

# Universal T169 row-1 weights used by R194, not T170's restricted theorem.
H=(1+z)*(z-1)**2;w=Q('1.61')+Q('2.38')*(z*z-1)+Q('3.80')*H
recip=1/Q('1.61')-Q('.77')*(z*z-1)/Q('1.61')**2+Q('.17')*H
for poly in [w-Q('1.50')*z*z,S.cancel((recip*w-z*z)/(z-1)**2)]:
 check01(poly,z)
 check01(poly,z,Q(1),Q(6))
 assert all(c>=0 for c in S.Poly(S.expand(poly.subs(z,z+6)),z).coeffs())
check01(Q('1.14')*z*z+Q('4.65')*H-1,z)
assert Q(28)-Q(1,15)/Q('.00288')>0
assert (3*Q('.0082')*Q('1.017')+Q(4,3)*Q('.0328')**2)<Q('.0266')
assert Q('.0266')/Q('1.6825')<Q('2.65')*Q('.006')
assert Q('.254')*Q('.032')**2/Q('1.6825')<Q('2.65')*Q('.00012')
print('R193 low-ratio polynomial and R194 universal weights pass')

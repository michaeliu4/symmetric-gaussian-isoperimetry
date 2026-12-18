"""Independent exact algebra and scalar bounds for the R294 ledger and R203 tail."""
from fractions import Fraction as F
from math import comb
import sympy as S
q=lambda x:S.Rational(str(x))
beta,r,u=S.symbols('beta r u')
blend=beta**2*(1+(q('.18')+q('.4')*beta+q('.3')*beta**4)*(1-beta))
rprime=S.diff(blend,beta)
assert S.expand(rprime-(q('2.36')*beta+q('.66')*beta**2-q('1.6')*beta**3+q('1.8')*beta**5-q('2.1')*beta**6))==0
def positive(p,var,lo,hi):
    t=S.Symbol('t');p=S.Poly(S.expand(p.subs(var,q(lo)+(q(hi)-q(lo))*t)),t);n=p.degree()
    vals=[sum(p.nth(i)*S.Rational(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1)]
    assert min(vals)>0
    return min(vals)
assert positive(S.diff(rprime,beta),beta,0,'.728')>0
assert blend.subs(beta,q('.728'))<q('.611')
assert rprime.subs(beta,q('.728'))/q('.68')<q('2.22')
eta=q('.20')*r*(1-r)*(1-q('.4')*r**5)
assert positive(-S.diff(eta,r,2),r,0,'.611')>0
assert S.diff(eta,r).subs(r,q('.611'))>q('-.059')
assert S.diff(eta,r).subs(r,0)==q('.20')
# Power bounds are decided by integer powers, with positive bases.
u0=S.Rational(5,12)
assert u0**79<q('.251')**50
assert u0**91<q('.20331')**50
assert u0**17>q('.05094')**5
assert u0**3<(q('.89')/q('1.15'))**10
assert q('.20954')-q('.26040')*q('.251')-q('.078')>0
assert q('.429')/q('1.82')>q('.2357')
assert q('.429')/q('1.82')+q('.20956')*q('.20331')-q('.26038')*q('.05094')<q('.2651')
# Slot/Cauchy and hinge constants.
for t,c in [('.62','.696'),('.69','.536')]:
    t=q(t);assert 2*(1-t*t)/(1+2*t*t)>q(c)
assert q('6.856')**2>47
for x,t,cap in [('.38','.69','.100'),('.25820','.56','.03512')]:
    tt=q(t);gg=q('.33')*q('.73')**2*((tt-q('.18'))/q('.55'))**3
    upper=(q(x)-q('.18')+q('.0081')*q('6.856'))*gg/(tt-q('.09'))**2
    assert upper<q(cap),(x,float(upper));print('hinge upper',x,float(upper))
N=q('2.22')**2*(q('.291')**2+q('.793')*4*q('.695')**3/(27*q('1.15')))
assert N<q('.590')
assert q('2.4')-q('.021')-q('.590')>q('1.78')
assert q('.420')+q('.60')*q('.021')<q('.433')
assert q('.140')+q('.433')**2/(4*q('1.78'))<q('.167')
assert q('.745')*q('.185')*(q('1.75')+3*q('.185'))>q('.3176')
assert q('.611')*q('.2357')+(1-q('.611'))*q('.540225')-q('.0042')-q('.035')-q('.1225')+q('.3176')>q('.509')
assert q('.611')*q('.2357')+(1-q('.611'))*q('.540225')-q('.0042')-q('.035')-q('.1225')+q('.4752')>q('.666')
# Three terminal margins: exact square against the only radical.
for H,theta,P,e,target in [('.509','.696','1.14','.141','.03'),('.509','.536','.771','.141','.03'),('.666','.536','.97','.22','.13')]:
    H,theta,P,e,target=map(q,[H,theta,P,e,target]);v=H-q('.120')*P-q('.167')/theta-target
    assert v>0 and v*v>e*e*q('.120')/theta
    print('terminal lower',float(H-q('.120')*P-q('.167')/theta-e*S.sqrt(q('.120')/theta)))
# Completion retains the pre-shift L0 in E.
N,C,f,Z,X,Y,B,L,z,R=S.symbols('N C f Z X Y B L z R')
sub={C:f-Z-N,X:B*Y}
P=X*X*N+(2*X*N-Y*(f+R))**2/(4*C)
expected=Y**2*((f+R)**2/(4*(f-Z))+N*(2*B*(f-Z)-(f+R))**2/(4*(f-Z)*C))
assert S.cancel((P-expected).subs(sub))==0
E=X*(L+z*Z)+(2*X*N-Y*(f+R))*L/(2*C)
expected=X*z*Z+Y*L*(2*B*(f-Z)-(f+R))/(2*C)
assert S.cancel((E-expected).subs(sub))==0
# R294 drift cancellation, independent symbols.
s,dd,pp,zz,FF,cc,JJ,UU,b,xx,aa=S.symbols('s delta P z F c J U b x a')
expr=(pp-zz*s*FF-cc*JJ)*s*dd+(s*FF-UU+cc*s*dd)*JJ
assert S.expand((expr-(s*dd*pp-b*s**3*FF*(xx*zz-aa)-UU*JJ)).subs(JJ,s*zz*dd-b*s*s*(zz*xx-aa)))==0
# Actual pressure tent has favorable undifferentiated sign.
assert q('.94')**2+q('.254')*q('.94')*q('.38')-1<0
assert q('.25820')**2>S.Rational(1,15)
assert q('.006')+q('.04675')*q('.62')<q('.035')
print('All analytic interface checks passed.')
# Amended h still fits S98zzu: lift only the low arm; high arm unchanged.
s=S.Symbol('s')
height=q('.383278')*s*s-q('.155')*s**3-q('.235')*s**4
der=S.diff(height,s)/s
assert der.subs(s,q('.688'))>0 and der.subs(s,q('.689'))<0
assert q('.689')**2*(q('.383278')-q('.155')*q('.688')-q('.235')*q('.688')**2)<q('.07859')
assert positive(q('.085')-s*s*(q('.38')-q('.35')*s+q('.04375')*s*s),s,0,'.80')>0
assert positive(q('.085')-s*s*(q('.38')-q('.35')*s+q('.04375')*s*s),s,'.80','.90')>0
assert positive(q('.085')-s*s*(q('.38')-q('.35')*s+q('.04375')*s*s),s,'.90','1.32')>0
assert q('.89')**10>q('.811351')**10*q('1.14')**7
assert q('.90')+q('.085')/(1-q('.254')*q('.730'))<q('1.005')
print('Amended low-arm lift, unchanged high arm, wedge floor and tilted metric bound verified.')
# G244 constant selector price uses the true denominator including (1+s).
s=S.Symbol('s');rho=S.Rational(1,15)/q('.00288')
num=q('.28')*(28*(1+s)-rho)-s*s*(1+s)
assert num.subs(s,0)>0 and num.subs(s,q('2.4'))>0
assert S.expand(S.diff(num,s,2)+6*s+2)==0
assert 28-rho>0
ww=q('1.61')+q('2.38')*(s*s-1)+q('3.80')*(1+s)*(s-1)**2
for a,b in [('0','.58'),('.58','1'),('1','2.4')]:assert positive(ww,s,a,b)>0
assert q('.04')**2/q('.120')+q('.28')*(q('.50')-q('.25819'))**2<q('.042')
assert q('1.302')/q('31.46')<q('.042')
print('G244 .042 price bound verified with the true longitudinal denominator.')
# R190 primitive price: exact final polynomial and endpoint/radical bounds.
h=S.Symbol('h');P=27*q('.341')**2*(2*h+q('.046'))*(1+h)**3-h*(q('2.046')+h)**3
res=S.Poly(S.expand(P-(q('.144')-q('1.853')*h+q('6.712')*h*h)),h)
assert all(c>0 for c in res.all_coeffs())
assert q('1.853')**2<4*q('.144')*q('6.712')
m=q('.4591');rho=1-2*m*m
assert rho>0 and rho**3/46>(q('.25839')-2*m**3)**2
assert q('.25839')**2>S.Rational(1,15)
assert q('.25819889')**2>S.Rational(1,15)
assert 6*q('.341')*q('.38')*(q('.25819889')-q('.25'))<q('.006375')
print('R190 diagonal polynomial and persistent primitive .006375 cost verified.')
# Directed cap substitutions in the R293 angular prices.
from itertools import product
x,mu,c,u=S.symbols('x mu c u');A=x-q('.50');C=mu-q('.35');G=c-q('.20');D=u-q('.65')
basis=[1,A,C,G,D,A*C,A*G,A*D,C*G,C*D,G*D]
def poly(coeff):return sum(q(v)*b for v,b in zip(coeff,basis))/1000
def corner_min(expr,ranges):
 return min(expr.subs(dict(zip([x,mu,c,u],vals))) for vals in product(*[(q(a),q(b)) for a,b in ranges]))
base=[None,-2553,599,515,-2123,-1947,-1243,6304,1890,1232,-666]
for i,h in enumerate([1427,1456,1480,1503,1523,1540]):
 K=poly([h]+base[1:]);lo=q('.38')+q('.02')*i;hi=lo+q('.02')
 assert corner_min(S.diff(mu*K,mu),[(lo,hi),(0,'.44'),('.14','.34'),('.40','1.05')])>0
K=poly([1584,-2255,592,563,-2034,-7798,-3828,3978,6115,201,-1587])
assert corner_min(S.diff(mu*K,mu),[('.38','.50'),('.25','.44'),('.21','.27'),('.55','.84')])>0
K=poly([1607,-2128,690,543,-2170,-6076,-4873,4698,6142,1086,-1401])
ran=[('.46','.50'),('.35','.43'),('.22','.27'),('.56','.72')]
assert corner_min(K,ran)>q('1.45')
assert corner_min(S.diff(K,mu),ran)>q('.71')
assert q('.06275')+q('.185')*(2*q('.28')-q('.39'))>0
print('R293 base/center/wide monotonic cap substitutions and R292K increment verified.')

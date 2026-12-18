"""Exact polynomial checks of reciprocal-polar costs after the stated matrix estimates.
Includes piecewise r ranges, variance compensators, and small-D trace gain.
"""
import sympy as s
from itertools import product
from math import comb
q=s.Rational
r,z,l=s.symbols('r z l');u,v,w=s.symbols('u v w')
def bern(expr,vars):
 p=s.Poly(s.expand(expr),*vars,domain=s.QQ);degs=p.degree_list();degs=tuple(max(0,x) for x in degs)
 return [sum(c*s.prod(q(comb(i,j),comb(n,j)) for i,j,n in zip(idx,ex,degs)) for ex,c in p.terms() if all(j<=i for i,j in zip(idx,ex))) for idx in product(*(range(n+1) for n in degs))]
def pos(name,expr,subs,vars):
 expr=s.cancel(expr.subs(subs));num,den=s.fraction(expr)
 assert min(bern(den,vars))>0,(name,'denominator')
 b=bern(num,vars);assert min(b)>0,(name,float(min(b)))
 print(name,'Bernstein numerator minimum',float(min(b)))
for tag,lo,hi,rho,m in [('T261-left','0','.067',q('.248')+q('.65')*r,q('.103')+q('.69')*r),('T261-right','.067','.1281',q('.295'),q('.149'))]:
 n=q('.101')+q('.41')*r;ss=q('.017')*z;ell=rho+q('.002')
 Z=(rho+q('.005'))*m*n+2*ss*q('.065');O=(q('1.125')*rho+q('.004'))*m*m+2*ss*q('.297')**2
 cost=q('.381')*(2*ell*Z/q('1.329')+q('.18')*O*(q('1.128')/q('1.329')+q('1.20')*q('.381')/q('1.7676')))
 pos(tag+' covariance',q('.000610')+q('.014')*r+q('.00061')*z-cost,{r:q(lo)+(q(hi)-q(lo))*u,z:q('.448')*v},[u,v])
 coeff=q('.00061')+q('.18')*(q('.017')*(q('1.254')+q('.766')*z+(-q('1.394')+3*z*z)*l/2)+q('.01213')/q('.068')*l/2-q('.430')*q('.18')*z*l/2)
 # Budget used in T261 includes the separate .000610+.014r.
 pos('T261 full z coefficient',q('.009')-q('.011')*(q('.29')-l)-coeff,{l:q('.29')*u,z:q('.448')*v},[u,v])
for tag,lo,hi,rho,m in [('T264-left','0','.075',q('.270')+q('.8')*r,q('.111')+q('.6')*r),('T264-right','.075','.14612',q('.332'),q('.156'))]:
 n=q('.109')+q('.46')*r;ss=q('.021')*z;ell=rho+q('.002')
 Z=(rho+q('.005'))*m*n+2*ss*q('.083');O=(q('1.125')*rho+q('.004'))*m*m+2*ss*q('.334')**2
 cost=q('.394')*(2*ell*Z/q('1.3')+q('.20')*O*(q('.895')/q('1.3')+q('1.20')*q('.394')/q('1.69')))
 pos(tag+' covariance',q('.00085')+q('.019')*r+q('.001064')*z-cost,{r:q(lo)+(q(hi)-q(lo))*u,z:q('.49')*v},[u,v])
coeff=q('.001064')+q('.20')*(q('.021')*(q('1.11')-q('.78')*l/2)+q('.01455')*l/(2*q('.084')))
pos('T264 full z coefficient',q('.01060')-q('.015')*(q('.31')-l)-coeff,{l:q('.31')*u},[u])
# T265 raw completion, bounded sqrt(v0) by .394 after establishing monotonicity.
D=z*z;v0=q('.155');H4=q('.01640')+q('.00760')*r+q('.00278')*D
cost=q('.22')*(q('.023')*(q('1.071')+(q('1.555')-3+3*D)*v0)+H4*v0/q('.092'))+q('.394')*(q('1.463')*(q('.00237')+q('.0397')*r)+q('3.20')*q('.14')*q('.0077')*D+q('.046')*q('.58')*(q('.111')+q('.475')*r))+q('.22')*q('.155')*q('.0077')*q('.48')*D
pos('T265 completion',q('.01293')+q('.03080')*r+q('.00495')*D-cost,{r:q('.152')*u,z:q('.48')*v},[u,v])
slope=(q('.22')*(q('.023')*(q('1.555')-3)+q('.01640')/q('.092'))+(q('1.463')*q('.00237')+q('.046')*q('.58')*q('.111'))/(2*q('.394')))/2
assert slope>q('.019');print('T265 lambda slope',float(slope))
# T267 improved trace-stability coefficient across physical B,D.
B=q('.03576')+(q('.0484')-q('.03576'))*u;DD=q('.0676')*v;J=1+DD-B
expr=3/J-(2-2*B+6*B/J)**2/8-q('2.31')
pos('T267 reciprocal trace',expr,{},[u,v])
# T267 last scalar maximum in v0; write sqrt(v0)=x and certify derivative on [0,sqrt(.153)] using .392 upper.
x=s.Symbol('x');aa=q('.22')*(q('.027')*(-q('5.092'))+q('.01265')/q('.108'));bb=q('.00227')+q('.054')*q('.0243')
assert aa<0 and 2*aa*q('.392')+bb>0
# .391153422 is a rational upper bound for sqrt(.153).
assert q('.391153422')**2>q('.153')
intercept=q('.22')*q('.027')*(q('.496')+q('.648'))+aa*q('.153')+bb*q('.391153422')
assert intercept<q('.00752');print('T267 intercept',float(intercept))
assert q('.00752')+q('.00384')**2/(4*(q('.004')+q('.434')*(q('.032')-q('.0231'))))<q('.008')
print('All listed polar-price completion checks passed exact arithmetic.')

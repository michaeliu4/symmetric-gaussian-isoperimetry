import sympy as S
from fractions import Fraction as Q

# Independently reconstruct G267's large-s covariance quartic.
s,r,z=S.symbols('s r z'); q=S.Rational
m=q('.85')+q('.132')*r; c=1-q('.14')*(s+q('.26824'))
F=q('2.2')*(s-m+m*c)**2-c*(s-m)*(m*m+(s+m)*(s-q('.14')))
poly=S.Poly(S.expand(F),r)
assert S.expand(poly.coeff_monomial(r**3)-c*q('.132')**3)==0
coef=[poly.coeff_monomial(r**i) for i in range(3)]
bern=[coef[0],coef[0]+coef[1]/2,sum(coef)]
for i,B in enumerate(bern):
 P=S.Poly(S.expand(B.subs(s,z+q('3.6'))),z)
 A,Bp,C,D,E=[P.coeff_monomial(z**j) for j in [4,3,2,1,0]]
 residual=C-q('1.7')*Bp-D*D/(4*E)
 assert A==q('.14') and Bp==q('1.0339536') and E>q('.524') and residual>q('.176')
 print('G267 quartic',i,'E=',float(E),'residual=',float(residual))

U=Q('.3074');lo=Q('.26824');om=Q('4.94');C=Q('2.78');A=Q('.30');r0=C/(4*om*A);h=U*Q('.732')/(4*om*A);z0=(h+U/2)**2/(4*r0);Bplus=Q('.241')*U;Bminus=Q('.14')*lo
J0=(1-r0)*Bplus+(om-1)*A*U*U+Q('.982')*h+z0
alpha=(1-r0)*Bminus*Q('.85')**2+A*lo*lo*om*Q('1.42')+2*z0-Q('.15')*U
beta=2*r0*Bplus*Q('.982')+2*h+U/2
eps=r0*(2-Bplus)-Q('2.20')*U
assert 2-r0>Q('1.531') and J0<Q('.208') and alpha-beta*beta/(4*eps)>Q('.0611') and eps>0
print('G267 2-r,J0,alpha,beta,eps,residual:',*[float(x) for x in [2-r0,J0,alpha,beta,eps,alpha-beta*beta/(4*eps)]])
assert Q('.34')*Q('.962')/U-1>Q('1.33')/(54*Q('.732'))
assert 2-Q('1.25')*U*Q('.982')>Q('1.615')
assert 2-Q('.982')**4/Q('1.615')>Q('1.42')
# Exact pointwise shape positivity premises for all old/new tuples.
rows=[(47,'1.1','1.915','3.552'),(47,'1.9','4.900','9.608'),(32,'1.17','2.50','4.8744'),(47,'1.17','2.55','4.8744'),(32,'1.21','2.74','5.363'),(32,'1.26','3','5.878'),(32,'1.32','3.26','6.396'),(32,'1.45','3.78','7.435'),(47,'1.33','2.78','5.399'),(47,'1.45','3.30','6.435'),(47,'1.58','3.82','7.474')]
for slots,lam,C,o in rows:
 lam,C,o=map(Q,(lam,C,o));assert C>lam and 3*C>lam+o and 3*C>3*lam
 print('shape tuple',slots,lam,C,o,'diagonal lower',float(3*C-max(o+lam,3*lam)))
# Actual interfaces, before any metric/cubic feedback.
assert Q('.241')**2*25>Q('1.45')
assert (Q('.241')+U*Q('.441')/(1-U*Q('.241')))/Q('.862')<Q('.45')
for c,g,eta,Y,sigma in [('.76','.475','.92','.84','.565'),('.80','.475','.92','.84','.565'),('1.20','.456','.91','.85','.50')]:
 c,g,eta,Y,sigma=map(Q,(c,g,eta,Y,sigma));K=Q('1.531');qq=(1-U*U*g)*(1-U*c);hh=lo*c*g;jj=qq-hh*U*U;dd=qq*eta-hh*(1+1/sigma)*U*U*(Y/g)**2
 bound=(Q('.30')+(1+U*U/8)/(4*K*dd)-K*hh)/(K*jj-Q('.208'))
 assert dd>0 and K*jj>Q('.208')
 print('G267 conditional',float(dd),float(bound))

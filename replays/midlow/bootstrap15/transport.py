from fractions import Fraction as F
from math import isqrt
import sympy as S
from math import comb
def q(x):return F(str(x))
def lo(x):return F(isqrt(x.numerator*10**30//x.denominator),10**15)
def hi(x):return lo(x)+F(1,10**15)
def moment(j,c,up):
 if j==0:return (hi if up else lo)(q('3.141592653589794' if up else '3.141592653589793')/(2*c))
 if j==1:return 1/c
 return F(j-1)*moment(j-2,c,up)/c
for cc,b2,b3 in [('1.932','.177','.129'),('1.941','.175','.1274')]:
 c=q(cc);b=q('.2591')
 I2=(moment(2,c,1)-b*moment(3,c,0)+b*b*moment(4,c,1)/2)/2
 I3=(moment(3,c,1)-b*moment(4,c,0)+b*b*moment(5,c,1)/2)/3
 assert I2<q(b2) and I3<q(b3);print('flat',cc,float(I2),float(I3))
xi=q('.2581');arg=-q('1.33')*q('.262')+q('.2591')*xi+q('.932')*q('3.323')*xi/(3+q('4.063')*xi)
Elow=1+arg+arg*arg/2+arg**3/6
Fl=q('.932')*Elow/(6*(1+q('.998')*xi)**2)
assert Fl>q('.09029');assert Fl+q('.2591')*q('.16725')>q('.1335')
print('V220 derivative F lower',float(Fl))

t,r,e=S.symbols('t r e');R=S.Rational
def bern(expr,var,a,b):
 P=S.Poly(S.expand(expr.subs(var,a+(b-a)*var)),var);d=P.degree()
 z=min(sum(P.nth(k)*R(comb(j,k),comb(d,k)) for k in range(j+1)) for j in range(d+1))
 assert z>0;return z
for U,U1,z,price,cuts in [('1.3917','1.397','1','.170',['0','1']),('1.3933','1.398','.976','.157',['0','.4','1'])]:
 U,U1,z,price=map(R,[U,U1,z,price]);s=2*t/(1-t*t);v=(1+t*t)/(1-t*t);b=R('.139')
 expr=(z+s)*(R('1.253315')*((2*U+v)/(2*U**3*v*(U+v)**2)+b*b*(2*U**3+4*U*U*v+6*U*v*v+3*v**3)/(4*U**5*v**3*(U+v)**2))-b/(U1**4*v*v))
 P=S.cancel((price-expr)*(1+t*t)**3*(1+U+(1-U)*t*t)**2)
 assert S.Poly(P,t).degree()==10
 for a,b in zip(cuts,cuts[1:]):print('radial',float(price),a,b,float(bern(P,t,R(a),R(b))))

P=R('1.915')*(1-R('.97')*r*r+R('.0585')*e*r-R('.0238')*e*e)+R('.1941')*(e*e+e*r)
A=1-R('.0585')*e*e-R('.1048')*e*r
H=R('3.2')*A*A-R('.1941')*e*e*P
C=R('.1274')*R('.262')/R('.941')*(1-R('.0585')*e*e)+R('.262')**2*(R('.175')*e*e+R('.157')*(R('.976')*e*e+e*r))
assert P.subs({r:R('1.03'),e:0})<0 # records the prose overstatement, outside feasible moment states.
assert A.subs({r:R('1.04'),e:R('1.115')})>0
P1=P.subs(e,R('1.115'));H1=H.subs(e,R('1.115'));C1=C.subs(e,R('1.115'))
assert bern(P1,r,0,R('1.04'))>0 and bern(H1,r,0,R('1.04'))>0
f=S.Poly(S.expand((R('.480')*R('.1335')*H1-P1*C1).subs(r,r+R('.32'))),r)
cs=[f.nth(i) for i in range(4)];assert all(c>0 for c in cs)
lower=cs[0]-cs[1]**2/(4*(cs[2]-R('.32')*cs[3]));assert lower>0
print('V223 final cubic coefficients',list(map(float,cs)),'lower',float(lower))
for d,a in zip(range(25,29),map(R,['.2040','.2008','.1977','.1948'])):
 assert R('.2495')-a>R('.480')*(d*a*a+R('.262')*a-1)
for k,h in [(R('.660'),R('.2049')),(R('.586'),R('.2056'))]:
 assert R('.2495')-h>k*(24*h*h+R('.262')*h-1)
print('V220/V223 transport checks PASS (using feasible P>=0 restriction)')

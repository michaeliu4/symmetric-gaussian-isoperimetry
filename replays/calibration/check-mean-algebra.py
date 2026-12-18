"""Independent symbolic reconstruction of the B136/B189 averaging step."""
import sympy as S
m,b,B,w,L,Q,C,g,M,I,D,A,J,F,C0=S.symbols('m b B w L Q C g M I D A J F C0')
delta=1-B/2
c=S.Rational(1025,1000)-B
v=(Q-m*m)/(b*b)
hb=(2*m*C+(2*B*m+g)*(v-m*m*w))/(4*m+g)
variance=b*b*((M/m)*hb+(1-M/m)*v+M*(M-m)*w)
base=C0+A*(Q-1)+J*(S.Rational(25,1000)-B)+F*((S.Rational(25,1000)-B)**2+b*b*L/2)
EP=base+I*(m-M*c)+D*(variance+(m-M*c)**2)
Cstar=base-I*M*c+D*(Q+M*M*(c*c+b*b*w)-M*delta*(1+b*b*w)*g/4)
alpha=I+D*M*(delta*(1+b*b*w)-2*(c+b*b*w))
Kstar=D*M*(4*delta*Q-2*b*b*C-delta*g*g*(1+b*b*w)/4)
assert S.cancel(EP-(Cstar+alpha*m-Kstar/(4*m+g)))==0
# Stable polynomial numerator used in each actual mean program.
coeff=I+D*M*(B-S.Rational(5,100)-B*b*b*w)
Dbase=base-I*M*c+D*(Q+M*M*(c*c+b*b*w))
assert S.expand(Cstar-alpha*g/4-(Dbase-coeff*g/4))==0
assert S.expand(delta*(1+b*b*w)-2*(c+b*b*w)-(-S.Rational(105,100)+3*B/2-(1+B/2)*b*b*w))==0
# The coefficient of gamma in the pre-AMGM division is mL/2,
# so its maximum is at an endpoint (convex or increasing).
c0,omega=S.symbols('c0 omega')
hgamma=hb.subs(C,c0+L*(g-omega)**2/4)
quot,rem=S.div(S.together(hgamma*(4*m+g)),4*m+g,g)
assert S.expand(quot).coeff(g)==m*L/2
print('PASS: exact covariance averaging, stable numerator, alpha sign and endpoint quotient identities')

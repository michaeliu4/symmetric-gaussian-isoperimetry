"""Exact algebraic example and scalar multiplier identity; no shape inference."""
import sympy as S
q=S.Rational
F=S.Matrix([[q(3,4),q(1,5)],[q(1,5),q(1,2)]])
Sig=S.Matrix([[2,q(1,3)],[q(1,3),q(3,2)]])
C=S.Matrix([[q(1,5),q(1,30)],[q(1,30),q(1,6)]])
N=F*Sig.inv()*F+C
a=S.trace(N)/S.trace(F);Delta=N-a*F;M=F*Sig.inv()
J=S.trace(C*F.inv()*C);gamma_over_b=S.trace(Delta*F.inv()*Delta)
m0=S.trace(C);m1=S.trace(C*F*Sig.inv())
assert S.trace(Delta)==0 and F*Sig!=Sig*F and C*F!=F*C
lhs=S.trace(M*Delta);printed=gamma_over_b+a*m0-m1
assert S.simplify(lhs-printed+J)==0 and J>0
print('Noncommuting algebraic example: printed minus actual =',J)
print('This example checks the identity, not realization by a Gaussian minimizer.')
# Derive the exact coefficient multiplying the retained trace term.
a,b,j,c,t,q0,A,tau,utr,z,beta,alpha,sigma,K=S.symbols('a b j c t q0 A tau utr z beta alpha sigma K',positive=True)
B=a*b;C0=2*z*(1+t)+2*alpha+2*t*beta+alpha**2
kd=(c/(2*B)+utr-A*tau**2)/C0
zet=sigma*t*q0/(j/a+2*a/(j+B))
loss=b*kd*zet*j/sigma
expected=(c/S.Integer(2)+B*utr-A*B*tau**2)*t*q0/C0*j*(j+B)/(j*(j+B)+2*a*a)
assert S.factor(loss-expected)==0
assert S.expand(C0-2*t*(z+beta)-((alpha+1)**2+2*z-1))==0
print('Exact normalized loss identity and C0 decomposition PASS')

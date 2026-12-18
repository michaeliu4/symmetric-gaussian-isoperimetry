"""Independent symbolic normalization and square-completion identities."""
import sympy as s
W,xi,m,lam,N,u,G,b=s.symbols('W xi m lam N u G b')
# Width inequality after sigma=(W-xi)/m: collect, do not assume a sign
# on the xi coefficient.
rhs=(G*b*xi+m*lam*W)/(1-N)+u*(W-xi)/m
A0=m*lam+(1-N)*u/m
assert s.cancel((1-N)*(rhs-(W-1))-(1-N+A0*W+(G*b-(1-N)*u/m)*xi-(1-N)*W))==0
assert s.cancel((1-N+(G*b-(1-N)*u/m)*xi)/(1-N-A0)-(1+(A0+(G*b-(1-N)*u/m)*xi)/(1-N-A0)))==0

# Lower omega bound after W=1+omega.
omega=s.symbols('omega')
assert s.cancel((W-1)*(1-xi/W-m*lam)-m*lam-(W-1-m*lam*W**2/(W-xi))*(W-xi)/W)==0

# Completing the gamma-dependent loss in z=sqrt(J0-Jz gamma).
A,H,k,J0,Jz,phi,z=s.symbols('A H k J0 Jz phi z',positive=True)
center=A*Jz*s.sqrt(H*k)/phi
loss=2*A*s.sqrt(H/k)*z+phi*(J0-z*z)/(Jz*k)
complete=phi*J0/(Jz*k)+A*A*Jz*H/phi-phi*(z-center)**2/(Jz*k)
assert s.simplify(loss-complete)==0

# The exact capped H1 vertex used in the implementation.
e,D,v=s.symbols('e D v',nonnegative=True)
assert s.expand(D*D/6-s.Rational(3,2)*(D/3-e*v)**2-(e*D*v-s.Rational(3,2)*e*e*v*v))==0
print('PASS: width collection, omega lower bound, gamma loss completion, capped H1 identity')

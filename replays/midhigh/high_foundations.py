"""Fresh symbolic audit of the shared radial/normal residual cancellations."""
import sympy as s
B,L,R,v,k,S,x,z,delta,eta,dp,h,t,Q,Z2,a,D=s.symbols('B L R v k S x z delta eta dp h t Q Z2 a D')
Gam=L+R; M=L-2*v; w=x+B*L
def chk(name,expr):
 assert s.cancel(expr)==0,name
 print(name,'identity passed')
# T223 adding even and odd Schur forms, before optimizing the shell moment.
raw=4*S+B*B*Gam-2*B*h-(w-B*Gam)**2/R-(w-2*h)**2/M
target=4*S+2*B*k-x*x/R-(x-2*k)**2/M
chk('T223 two-parity cancellation',(raw-target).subs(h,k+B*v))
chk('T223 harmonic completion',(x-2*k)**2/M+2*k*k/v-x*x/L-2*L*(k-v*x/L)**2/(v*M))
# T225's support-gradient normalization and optimum.
r,b,d0=s.symbols('r b d0')
chk('T225 r substitution',(2*r+2*v)**2-v*(2*d0-2*b*b*v-b*b*(2*r+2*v))-(4*r*r+4*(1+b*b)*v*v-2*(d0-(4+b*b)*r)*v))
# V231 f=H-zP: add diagonals, then subtract the two cross quotients.
tH=2*S+B*h
Ef2=tH-2*z*h+z*z*v
grad=4*S-4*z*k+z*z*dp
sumdiag=2*(grad-Ef2)+B*B*Gam+2*B*z*delta+z*z*eta
oddCross=x-B*R-z*(L+delta)
evenCross=x-2*k+(B-z)*M
actual=sumdiag-oddCross**2/R-evenCross**2/M
claimed=target+2*z*(x*(Gam+delta)/R-4*k)+z*z*(2*dp-L+eta-(L+delta)**2/R)
chk('V231 support-shift quadratic',(actual-claimed).subs(h,k+B*v))
# V234 matrices from product rule: Q(P,H)=w-2h, odd(Pnu,Hnu)=4k-w-Bdelta.
EqHP=2*k+h-w
chk('V234 odd cross',2*k+EqHP-h-B*delta-(4*k-w-B*delta))
# V234/V235 common dual before and after free-line support-gradient payment.
alpha,beta,tau,rho,et,j,p0,sigma=s.symbols('alpha beta tau rho et j p0 sigma')
even=Q-2*z*(w-2*h)+z*z*(L-2*v)
qgram=2*S-B*h-Q+2*alpha*(3*h-2*B*v-w)+alpha*alpha*(dp-L+v)
odd=4*S+B*B*Gam-2*B*h-Q-2*beta*(x-B*R)+beta*beta*R
free11=B*D+(1+D-B)*L-x-dp
free12=B*(D-v)-2*(h-B*v)
free22=B*(D-v)+(B-2)*h-Z2
var=2*S-B*(h-B*v)-2*j*(h-B*v)+j*j*v
total=(1+tau)*even+qgram+tau*odd+alpha*alpha*(free11-2*rho*free12+rho*rho*free22)+et*var
total=s.expand(total.subs(Z2,-(1+D)*v).subs(S,a*a*(D-v)))
C=2*z*(1+tau)+2*alpha+2*tau*beta+alpha*alpha
AA=(2+4*tau+2*et)*a*a+alpha*alpha*(1-rho)**2*B
LL=(1+tau)*z*z-2*B*(z*(1+tau)+alpha)+alpha*alpha*(D-B)+tau*B*B
HH=4*z*(1+tau)+6*alpha-B*(1+2*tau)+alpha*alpha*(4*rho+rho*rho*(B-2))-et*(B+2*j)
VV=alpha*alpha-4*alpha*B-2*(1+tau)*z*z-(2+4*tau+2*et)*a*a-alpha*alpha*B*(2*rho+rho*rho)+alpha*alpha*rho*rho*(1+D)+et*(B+j)**2
rhs=AA*D+LL*L+tau*(beta+B)**2*R+HH*h+VV*v-C*x
chk('V235 complete parity/free-line dual',total-rhs)
# T230 subtracting the exact T229 shell lower bound.
mi,ui=s.symbols('mi ui')
low=sigma*(2*p0*((h-B*D)/a+(beta+B)*mi)-p0*p0*ui)
rhs230=(AA+2*sigma*tau*p0*B/a)*D+LL*L+tau*(beta+B)**2*R+(HH-2*sigma*tau*p0/a)*h+VV*v-C*x-2*sigma*tau*p0*(beta+B)*mi+sigma*tau*p0*p0*ui
chk('T230 inverse-shell subtraction',total-tau*low-rhs230)
# V233 interior contact factorization; identify the discarded zero first moment.
u,g,zz,y,lam,tt=s.symbols('u g zz y lam tt')
f=(1-lam*u)*(u-y)**2
main=lam*g*zz*(1+tt/y)**2*(u-y)**2/u+(1-lam*(g+zz+2*tt))*(u-y)**2-lam*(y-g)*(zz-y)*tt*tt/y+lam*(u-g)*(zz-u)*(u-y-tt)**2/u
rem=s.cancel((f-main)/(u-y))
assert not rem.has(u)
print('V233 interior chord: remaining coefficient times zero first moment',rem)
# T229 endpoint comparison, including the noncommutation spread term.
X,p,q,ell,c0=s.symbols('X p q ell c0')
diff=p*u-q*(u*u+c0*(u-X)**2)+ell/u-(p*X-q*X*X+ell/X)
chk('T229 endpoint factor',diff-(X-u)*((1-c0)*q*X+(1+c0)*q*u+ell/(X*u)-p))
# T231 normal-column recovery and signed covariance cancellation.
K,k0,xi,et0,j0,ww,yy,uu=s.symbols('K k0 xi et0 j0 ww yy uu')
uu=K*yy*xi/(4*k0*et0*(B+j0))
newcost=k0*et0*((2*uu*B+uu*uu*b*ww)*Gam+2*uu*(B+j0)*delta)
recovery=K*yy*(xi*(Gam+delta)/2-xi*xi*(h-B*v)/4)
got=s.expand(recovery-newcost)
claimed=(K*yy*xi/2-k0*et0*(2*uu*B+uu*uu*b*ww))*Gam-K*yy*xi*xi*h/4+B*K*yy*xi*xi*v/4
chk('T231 delta cancellation and h/v signs',got-claimed)
assert s.cancel(s.diff(got,delta))==0
print('ALL SYMBOLIC IDENTITIES PASSED')

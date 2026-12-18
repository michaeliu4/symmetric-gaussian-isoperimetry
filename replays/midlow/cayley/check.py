"""Exact elementary controls accompanying the analytic Cayley reconstruction."""
import sympy as S
from fractions import Fraction as F
from math import comb
y,z,a,x,t,c,l,eps,V,B,d,Hs=S.symbols('y z a x t c l eps V B d Hs')
eta=lambda y:2*(y-1)/(y+1)
psi=lambda y:(y-1-t)**2/(1+a*y)
quot=S.cancel((y-z)*(psi(y)-psi(z))/(eta(y)-eta(z))**2)
expected=(1+y)**2*(1+z)**2*(y+z+a*y*z-2*(1+t)-a*(1+t)**2)/(16*(1+a*y)*(1+a*z))
assert S.cancel(quot-expected)==0

# Fixed (1+y)(1+z), q=y+z. At alpha<=1 both adverse monotonicities agree.
q=S.symbols('q');prod=(1+x)**2
assert S.diff(q+a*(prod-1-q),q)==1-a
assert S.diff(1+a*q+a*a*(prod-1-q),q)==a-a*a
assert S.factor(2*(1+a*x)**2-(2+a*(1+x)))==a*(2*a*x*x+3*x-1)
maximum=F(2)*F(8,5)**4*F(2,5)/16
small=F(4,3)**4*F(2,3)*(2+F('0.2581')*F(4,3))/16
assert maximum<F('.328') and small<F('.310')
print('unshifted paired maxima',float(maximum),float(small))
assert F('4.2')**5/3125<F('.42')
assert F('4.25')**5/3125<F('.445')

# The dimension-corrected upper variance coefficients come from an exact identity.
num=2*B+(2*d*eps+4)*l+8*eps*(S.Rational(1,8)+(1+Hs)*l/4)
assert S.expand(num-(2*B+eps+(2*d*eps+4+2*eps*(1+Hs))*l))==0

# Shifted moment identities, algebraically before integration.
u2=(y-c)*(y-1)**2/(1+a*y)
u1=(y-c)*(y-1)/(1+a*y)
u0=(y-c)/(1+a*y)
assert S.cancel((1+a)*u1+a*u2-(y-c)*(y-1))==0
assert S.cancel((1+a)*u0+a*u1-(y-c))==0
j=a*t/(1+a)
u0s,u1s,u2s,mu,nS=S.symbols('u0s u1s u2s mu nS')
expr=u2s-2*t*(mu-a*u2s)/(1+a)+t*t*(nS-a*(mu-a*u2s)/(1+a))/(1+a)
assert S.cancel(expr-((1+j)**2*u2s-(2*t+t*j)*mu/(1+a)+t*t*nS/(1+a)))==0

# R285 translated covariance .60 and R286 damping .59, including alpha substitutions.
def controls(poly,lo,hi):
 P=S.Poly(S.expand(poly.subs(x,lo+(hi-lo)*x)),x);dd=P.degree()
 return [sum(P.nth(k)*S.Rational(comb(i,k),comb(dd,k)) for k in range(i+1)) for i in range(dd+1)]
for alpha,cost,cuts in [(S.Rational('.20'),S.Rational('.60'),['0','.8','1.30']),
                        (S.Rational('.215'),S.Rational('.59'),['0','.7','.9','1.30'])]:
 poly=16*cost*(1+alpha*x)**2-(1+x)**4*(S.Rational('1.30')-x)*(2+alpha*(S.Rational('1.30')+x))
 for ll,rr in zip(cuts,cuts[1:]):
  cc=controls(poly,S.Rational(ll),S.Rational(rr));assert min(cc)>0
  print('shifted covariance',float(alpha),ll,rr,float(min(cc)))

# S98zzze two passes (all coefficients are supplied rational outward bounds).
for ss,ee,amax,GG,cf,uu,vv,ww,zz,hh,jj in [
 ('4','.0625','.25','2.080','.494','1.637','4.900','.3991','.1489','.456','.176'),
 ('2.75','.05797','.241','2.070','.515','1.446','4.110','.4249','.1209','.485','.210')]:
 ss,ee,amax,GG,cf,uu,vv,ww,zz,hh,jj=map(F,[ss,ee,amax,GG,cf,uu,vv,ww,zz,hh,jj])
 den=2-(F('1.138')+2*ss)*ee;assert den>0
 u=(2*F('1.138')+ee)/den;v=(38*ee+4+2*ee*(1+ss))/den
 # The second pass inherits B<=1.138 and may safely use this original upper bound.
 assert u<uu and v<vv
 w=(cf-F('.445')*ee*uu)/(1+cf*amax);zzactual=(cf*ee+F('.445')*ee*vv)/(1+cf*amax)
 assert w>ww and zzactual<zz
 assert F('1.629')*F('.597')*ww/(F('.25342')+F('.597'))>hh
 assert F('1.629')*(F('.22284')-F('.76')*zz)/(F('.25342')+F('.76'))>jj
 print('S98zzze pass',float(ss),float(u),float(v),float(w),float(zzactual))
print('Cayley identities and elementary controls PASS')

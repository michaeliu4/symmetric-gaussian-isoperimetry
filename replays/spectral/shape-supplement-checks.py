from fractions import Fraction as Q
from math import comb,factorial
from decimal import Decimal,localcontext
U=Q('.2714');lo=Q('.26824');Tp=Q('.1872');Lp=Q('.93')*Tp
# Rational square-root upper enclosures for R220's preliminary centers.
assert Q('.418')**2>Lp and Q('.447')**2>Tp/Q('.94')
assert Q('.396')**2>Q('4.8')*Lp*Tp
m2=Q('.94')-U*U*(Lp+(Q('.418')+Q('.447'))**2/2)
num=Q('.221')+U*(Tp-Q('.104')*Lp+U*Q('.396'))/Q('.94')
assert m2>Q('.948')**2 and num<Q('.32')*Q('.948')
print('R220 center margins',float(m2-Q('.948')**2),float(Q('.32')*Q('.948')-num))
# Exact gamma-series certificates specified in R220/R242.
eps0=Q('.049');lam=Q('.975')/(2*eps0);k=13;A0=Q('1.52');J=Q('3.24');cc=k/lam
exp_lo=sum((lam*(J-A0))**i/factorial(i) for i in range(51))
cs=[]
for j in (1,2):
 value=(J/A0)**k/(eps0*J*(A0-cc)*exp_lo)*sum(Q(comb(k-1,i)*factorial(j+i))/(J**i*lam**(j+i+1)) for i in range(k))
 cs.append(value);assert value<[Q('.000489'),Q('.000147')][j-1]
print('R220 gamma upper',*[float(v) for v in cs])
assert ((J+eps0)*Q('.000489')+Q('.000147'))/Q('3.6')<Q('.00055')
# R306.3 as used by R220, including both tail costs.
C=Q('2.687');om=Q(5);A=Q('.28');ga=Q('.0425');tau=Q(1);F=Q('1.84');j=Q('1.40');bp=Q('.060');mn=Q('.948');tp=Q('.975');nu=Q('.32');rho=Q('.80');delta=Q('.00055')
r=C/(4*om*A);h=U*Q('.64')/(4*om*A);z0=(h+U*nu)**2/(4*r)
J0=(1-r)*bp+A*U*U*(om-1-tau)+h*tp+z0-ga
al=(1-r)*bp*mn*mn+A*U*U*(j*om-F)+2*z0-ga*(2+rho)*tp*tp
be=2*r*bp*tp+2*h+U*nu+2*ga*(1+rho)*tp
ep=r*(2-bp)-ga*rho
Dcoef=(A+(A*tau+ga/lo**2)*delta)/(1-r);Lcoef=J0/(1-r)
assert al-be*be/(4*ep)>Q('.000851') and Dcoef<Q('.53920') and Lcoef<Q('.16930')
print('R220 square and final coefficients',*[float(v) for v in [al,be,ep,al-be*be/(4*ep),Dcoef,Lcoef]])
# R227 trade valid at the actual 13/14 pressure.
assert Q('.02')-Q('.015')*Q('1.311')>0
assert 2-Q('2.2')*Q('.28194')>Q('1.379')
print('R227 trade margin',float(Q('.02')-Q('.015')*Q('1.311')))
# Exact lambda extrema on chi in [1/4,1].
lochi=Q(1,4);hichi=Q(1);vert=Q('.45')+Q('.98')/(2*Q('3.42'))
def L(x):v=x-Q('.45');return Q('1.24')+Q('.98')*v-Q('3.42')*v*v
assert min(L(lochi),L(hichi))>Q('.744') and L(vert)<Q('1.311')
print('R227 lambda interval',float(min(L(lochi),L(hichi))),float(L(vert)))

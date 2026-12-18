"""Exact outward scalar checks for T134 and T256/T256a.
Pi is enclosed by the explicit rational bracket used in T134.
"""
import rational_interval as mp
from fractions import Fraction
from math import factorial
Q=mp.mpf; B=Q('.15')
def arctan_bracket(x):
    lower=sum(((-1)**k)*x**(2*k+1)/(2*k+1) for k in range(20))
    upper=sum(((-1)**k)*x**(2*k+1)/(2*k+1) for k in range(19))
    return Q(lower.lo,upper.hi)
# Machin's identity, with alternating-series remainders.
computed_pi=16*arctan_bracket(Q(1)/5)-4*arctan_bracket(Q(1)/239)
assert Q('3.14159265358')<computed_pi<Q('3.14159265360')
pi=Q('3.14159265358','3.14159265360'); spi=mp.sqrt(pi)
def exp_pos(t):
    total=sum((t**k)/factorial(k) for k in range(16))
    tail=t**16/factorial(16)/(1-t/17)
    return Q(total.lo,(total+tail).hi)
def integral(x):
    terms=[((-1)**k)*x**(2*k+1)/(factorial(k)*(2*k+1)) for k in range(16)]
    lower=sum(terms); upper=sum(terms[:15])
    return Q(lower.lo,upper.hi)
def F(c): return exp_pos(c*c/4)*(spi/2-integral(c/2))
f38=F(Q('.38')); f114=F(Q('1.14'))
assert Q('.72416481')<f38<Q('.72416483')
assert Q('.51533178')<f114<Q('.51533180')
G=(1-Q('1.14')*f114)/2; H=(f114-Q('1.14')*G)/2
T=f38-f114-Q('.76')*G
omega=(2*T-Q('.76')**2*H)/(Q('.76')*T)
assert omega>Q('.586')
assert Q('1.13')>Q('1.5')/mp.sqrt(2-Q(5)/6*(B*mp.sqrt(6)/(1+B*mp.sqrt(6))))
assert 1/exp_pos(Q('.37'))>Q('.6907')
mass=Q(1)/6+B*spi/8
derivative=Q('.6907')*(Q(1)/6-spi*B/12-Q(5)*B*B/6+Q('.37')*mass)
assert derivative>Q('.1375')
assert 4*B/(3*(2-B*B)**2)+3*mp.sqrt(pi/2)/(2*(2-B*B)**2*mp.sqrt(2-B*B))<Q('.394')
assert spi/8-B/4-Q(15)*spi*B*B/128>Q('.179')
print('T134 Gaussian brackets/omega and T256 model derivatives: PASS')

for broad in [False,True]:
    if broad:
        D,u,lam,h,m,r0,J,j=map(Q,['.196','.651','.416','.944','.988','.16','1.05','.85'])
        first=Q('1.19'); center=Q('.661')
        assert (B*(Q('.75')+u*D)+D*B*B*mp.sqrt(h*(Q('2.5')*first+h)))/(m**3)<r0
        coeff=Q('1.21')
    else:
        D,u,lam,h,m,r0,J,j=map(Q,['.16','.60','.28','.695','.986','.178','.947','.69'])
        first=Q('1.078'); center=Q('.6063')
        assert (B*(1+u*D)+D*B*B*mp.sqrt(h*(Q('2.5')*first+h)))/(m**3)<r0
        coeff=Q('1.223')
    assert Q(108)/(Q('9.7')**2)+Q(7)*r0*r0/3<coeff
    assert (coeff*u+B*h)*(1/Q('.90625')+r0*r0/(coeff*Q('.9775')))<J
    jright=(mp.sqrt(J/2)+r0*mp.sqrt(lam/2))**2+D/(m**4)*(center+B*mp.sqrt(h*(Q('2.5')*j+h)))**2
    assert jright<j
    print('T256a' if broad else 'T256','angular/support inputs PASS')

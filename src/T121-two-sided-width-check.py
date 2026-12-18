"""Exact scalar checks for the T121 two-sided Gaussian tube argument."""
from fractions import Fraction as F
from math import factorial
q=lambda s:F(str(s))
pi0,pi1=q('3.14159265358'),q('3.14159265360')
b=q('.065'); a=q('1.854')
x0,x1=q('.9204603'),q('.9204604')
# Exact root brackets are chosen outward from sqrt(pi/(2a)).
assert x0*x0*2*a<pi0<pi1<x1*x1*2*a
F_lower=x0*(1+b*b/(2*a))-b/a-b**3/(3*a*a)
assert F_lower>q('.88642') and 4*q('.886227')**2>pi1
Fp_lower=(x0/a-b*2/a**2)/2
Fp_upper=x1/(2*a)
Fpp_lower=(3*x0/a**2-b*8/a**3)/4
assert q('.22')<Fp_lower and Fp_upper<q('.25') and q('.18')<Fpp_lower
assert 2*b*b<q('.18')/q('.25') and 2*b*b<q('.22')/x1
y=(73+b*b/a)/128
e=sum(y**k/factorial(k) for k in range(15))+y**15/factorial(15)/(1-y/16)
m=q('3.14159')*F(73**73,2**72*factorial(36)**2)
assert m>q('1.000003')*e**128
print('exterior F lower >',float(F_lower))
print('positive moments: -Fprime >',float(Fp_lower),'; Fsecond >',float(Fpp_lower))
print('rank-74 squared modal-width comparison factor >',float(m/e**128))

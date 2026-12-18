"""Exact arithmetic checks for B048's finite half-winner aperture."""
from fractions import Fraction as Q
from math import factorial
def ata(x,n):
    s=sum((((-1)**k)*x**(2*k+1)/Q(2*k+1) for k in range(n+1)),Q(0))
    t=s+(-1)**(n+1)*x**(2*n+3)/Q(2*n+3)
    return min(s,t),max(s,t)
def ep(x,n=165):
    assert 0<=x<n+2
    terms=[x**k/factorial(k) for k in range(n+1)]
    l=sum(terms,Q(0))
    h=l+terms[-1]*x/(n+1)/(1-x/Q(n+2))
    return l,h
a0,a1=ata(Q(1,5),40); b0,b1=ata(Q(1,239),16)
pi0,pi1=16*a0-4*b1,16*a1-4*b0
c0,c1=map(Q,['.56418958354775','.56418958354777'])
assert c0*c0*pi1<1<c1*c1*pi0
# Certified chi crossings and density at the 7/8 knot from the matching
# archived V074/G101 and V077/R121 rational CDF/area checks.
D0,D1=map(Q,['.0742937409585','.0742937409586'])
T0,T1=map(Q,['.0691707222185','.0691707222186'])
p0,p1=map(Q,['.5497335779825','.5497335779826'])
assert T1<D0 and p1<c0
b_upper=(c1-p0)/D0-(Q(17,10)*D0/2+ (Q(19,11)-Q(17,10))*(T0-T0*T0/(2*D0)))/c1
assert b_upper<Q('.080863')
# p_26/c = 5^25 / (2^12 12! c exp(25/2)).
# Compare squared to exp((.08163)^2) without logarithm or square roots.
A=Q(5**25,2**12*factorial(12))
w2_upper=ep(25+Q('.08163')**2)[1]
assert A*A>w2_upper*c1*c1
# Along 0<=t<=.007 the first pressure bound B(t)=B(0)D/(D-t)+19t/(11c).
s=Q('.007')
Bt=b_upper*D0/(D0-s)+Q(19,11)*s/c0
assert Bt<Q('.110705')
# Rank 14 width: (p_14/c)^2 = 13^13 /(2^12*(6!)^2*c^2*exp(13)).
A14=Q(13**13,(2**6*factorial(6))**2)
assert A14>c1*c1*ep(13+Q('.11314')**2)[1]
refined=b_upper-(Q(3,11)-Q(3,17))*(s-s*s/(2*D0))/c1
assert refined<Q('.079725')
# Rank 27 width: (p_27/c)^2 = 2*26^26 / ((25!!)^2*exp(26)).
den=1
for i in range(1,26,2): den*=i
A27=Q(2*26**26,den**2)
assert A27>ep(26+Q('.08005')**2)[1]
print('1/sqrt(pi) in',float(c0),float(c1))
print('half cusp b upper <',float(b_upper),'and < 0.080863')
print('rank-26 width lower > 0.08163 before the bootstrap')
print('all t <= .007: b(t) upper <',float(Bt),'; rank 14 lower > 0.11314')
print('refined half cusp b upper <',float(refined),'and < 0.079725')
print('rank-27 width lower > 0.08005; all effective ranks <= 27 excluded')

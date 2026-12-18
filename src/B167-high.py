"""Check the short k16 bridge for essential n>=56 in B167."""
from fractions import Fraction as Q
from math import isqrt, factorial
def p(s):return tuple(map(Q,s.split()))
def lo(x):return Q(isqrt(x.numerator*10**36//x.denominator),10**18)
def hi(x):return lo(x)+Q(1,10**18)
def expl(x):
 assert 0<=x<=Q('.5')
 return sum((-x)**j/factorial(j) for j in range(12))
b0,P,y0,y1,L0,l=p('.25083684 .254 .567 .560 .5095 1.019')
def Y(L):return (2/(b0*b0)+L)/57
def TT(y):return Q('.4')*(2*y-1-y*(2-y)/16)/(1-Q('2.198')/Q('5.12')-l*(Q('.1398')+Q('.064')*y))
assert Y(L0)<y0 and TT(y0)<Q('.086')
assert l*Q('.086')<Q('.088') and Y(Q('.088'))<y1
assert TT(y1)<Q('.072')
bY,T,L,V,v,j,hw,A=p('.037 .072 .074 .120 .151 .330 .168 .143')
assert y1*P<A and y1*P*P<bY and l*T<L
assert (hi(L)+hi(T/Q('.935'))) **2/2<v
h=L+hi(L*T/Q('.935'))
m=lo(1-bY-P*P*(L+v));t=lo(1-bY)
assert h+y1*((bY+P*P*(L+v))/(1+m)+P*P*L/(1+t))<hw
assert (hi(2*(Q('1.611')*T+P*h)/(2-Q('1.25')*P))+Q('.511')*hi(T/Q('.935')))**2<j
assert 2*y1-1==V
# Reuse S98zza / S98zzb reverse and tangent signs.
pi0,pi1=p('3.14159265 3.14159266')
P2=P*P
beta=lo(pi0)/8*expl(2*P/lo(pi0))/(1+4*P/(3*lo(pi0)))
cp=15*lo(pi0)/144*expl(Q('1.806')*P)/(1+Q('.75')*Q('1.806')*P)**4
cn=3*hi(pi1)/(16*Q('1.14')**2*lo(Q('1.14')))
def gamma(a,R):
 r=Q(R)
 return P*(hi(pi1)/(4*lo(2*r))*3+a*2/r)+a*(15*hi(2*pi1)/(8*r*lo(r))+a*6/(r*r))
assert gamma(A,2)/2<Q('.24') and gamma(A,3)<Q('.5')
assert beta>Q('.139') and (cn-cp)/2<Q('.104')
assert Q('.138')+Q('.252')*A<Q('.176') and Q('.812')/3+A*2/27<Q('.288')
f1=expl(Q('1.33')*P-Q('3.323')*A/(3*(1+Q('.75')*A*6/Q('3.323'))))/(6*(1+Q('.75')*A*Q('1.33'))**2)
assert f1>Q('.103')
fu=1/(6*Q('1.14')**2)
pr=(hi(V*Q('.62')*T)+P*hi(L*j)/2)/(1-bY)
# Existence is impossible even before the favorable B142 signed residual.
lower=Q('.4058')*((1-P2)*Q('.103')+b0*(Q('.139')-Q('.104')/2))
upper=fu*max(T,pr)+P*(Q('.183')*L+Q('.176')*hw)
assert lower>upper
for name,z in [('y step 1',Y(L0)),('T step 1',TT(y0)),('y step 2',Y(Q('.088'))),('T step 2',TT(y1)),('h',h),('projected term',pr),('hazard lower',lower),('hazard upper',upper),('gap',lower-upper)]:
 print(name,float(z))


# k15: keep the actual B158/R240 roof coupled to the S80 trace bound.
import sympy as S
from math import comb
z=S.symbols('z'); Pq=S.Rational
a0,a1=map(Pq,['.25910','.26195']); b=a0+(a1-a0)*z
A=Pq('.25807000')-3*Pq('.26194185')+Pq('.26194185')**2/2
N=2+(b+Pq('.76'))*(3*b-b*b/2+A);D=58*b+Pq('.76')
def benmin(f):
 g=S.Poly(f,z);p=g.degree()
 return min(sum(g.nth(i)*Pq(comb(j,i),comb(p,i)) for i in range(j+1)) for j in range(p+1))
# Y=N/(bD)≥y_0=2/(57b²)>.50 at all these pressures.
for v in [57*b*N-2*D,4-57*a1*a1]:
 assert v>0 if not v.has(z) else benmin(v)>0
assert benmin(3477*b*b-232)>0
m=benmin(59*b*N*D-D*D-58*N*N)
assert m>0
print('k15 numerator of -VA at Y, min Bernstein',float(m))

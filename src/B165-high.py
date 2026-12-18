"""Check the short k16 bridge for essential n>=58 in B165."""
from fractions import Fraction as Q
from math import isqrt, factorial
def p(s):return tuple(map(Q,s.split()))
def lo(x):return Q(isqrt(x.numerator*10**36//x.denominator),10**18)
def hi(x):return lo(x)+Q(1,10**18)
def expl(x):
 assert 0<=x<=Q('.5')
 return sum((-x)**j/factorial(j) for j in range(12))
b0,P,y0,y1,L0,l=p('.25083684 .254 .548 .540 .5095 1.019')
def Y(L):return (2/(b0*b0)+L)/59
def TT(y):return Q('.4')*(2*y-1-y*(2-y)/16)/(1-Q('2.198')/Q('5.12')-l*(Q('.1398')+Q('.064')*y))
assert Y(L0)<y0 and TT(y0)<Q('.048')
assert l*Q('.048')<Q('.049') and Y(Q('.049'))<y1
assert TT(y1)<Q('.032')
bY,T,L,V,v,j,hw,A=p('.035 .032 .033 .080 .070 .145 .085 .138')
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
assert gamma(A,2)/2<Q('.235') and gamma(A,3)<Q('.5')
assert beta>Q('.139') and (cn-cp)/2<Q('.104')
assert Q('.138')+Q('.252')*A<Q('.175') and Q('.812')/3+A*2/27<Q('.288')
f1=expl(Q('1.33')*P-Q('3.323')*A/(3*(1+Q('.75')*A*6/Q('3.323'))))/(6*(1+Q('.75')*A*Q('1.33'))**2)
assert f1>Q('.104')
fu=1/(6*Q('1.14')**2)
pr=(hi(V*Q('.62')*T)+P*hi(L*j)/2)/(1-bY)
# Existence is impossible even before the favorable B142 signed residual.
lower=Q('.4258')*((1-P2)*Q('.104')+b0*(Q('.139')-Q('.104')/2))
upper=fu*max(T,pr)+P*(Q('.183')*L+Q('.175')*hw)
assert lower>upper
for name,z in [('y step 1',Y(L0)),('T step 1',TT(y0)),('y step 2',Y(Q('.049'))),('T step 2',TT(y1)),('h',h),('projected term',pr),('hazard lower',lower),('hazard upper',upper),('gap',lower-upper)]:
 print(name,float(z))

# At the next tie k15 no exterior tangent or k15 compression is needed.
b=Q('.25910')
assert (1+Q('.76')/b)/2<2
assert 2/(59*b*b)<Q('.505')
assert Q('.505')+Q(2,59)<Q('.539')
c=Q(2,59)-Q('.461')*b*b
Vupper=Q('.010')-Q('.75')*b*b+2*max(0,c)
assert Vupper<0
print('k15 V_A upper',float(Vupper))

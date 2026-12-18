"""Two exact auxiliary checks for the higher-pressure rank transfer."""
import sympy as S
from math import comb
from fractions import Fraction as Q
s=S.symbols('t');R=S.Rational('1.4142');A=1+s*s;B=1-s*s;C=A+R*B;E=B+2*s
p=S.Rational
c=p('.195');g=p('.137')
D=g*A**3*C*C+c/4*E*A*B*C*C-p('1.253315')*E*B*((2*R*B+A)*A*A/(2*R**3)+c*c/2*(2*R**3*B**3+4*R*R*B*B*A+6*R*B*A*A+3*A**3)/(2*R**5))
def bern(a,b):
 m=S.Poly(D.subs(s,a+(b-a)*s),s);n=m.degree()
 return min(sum(m.nth(i)*p(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1))
def certify(a,b,k=0):
 lo=bern(a,b)
 if lo>0:return k,lo
 assert k<12
 a0,m=certify(a,(a+b)/2,k+1);b0,n=certify((a+b)/2,b,k+1)
 return max(a0,b0),min(m,n)
d,x=certify(p(0),p(1))
print('R238 .195 exponential, .137 tangent',d,float(x))
for P,c,eta in [[Q('.23'),Q('.920'),Q('.266')],[Q('.24'),Q('.956'),Q('.284')],[Q('.25'),Q('.994'),Q('.304')]]:
 r=Q('.534')*P/(c*(c-Q('.759')*P)**2)
 assert r<1-eta
 for r in [0,r]:
  D=P*((Q('.451')+Q('.471')*P)/c-r)/(Q('.471')*Q('.451')*(2-Q('1.25')*P))
  E0=P*P*((1-r)/eta-r/(1-eta))/(Q('.911')-Q('.355'))
  I=D*(Q('2.374')*Q('.534')+Q('.740')*P)+Q('.911')*r/((1-eta)*(Q('.911')-Q('.355')))+Q('.370')*E0
  J2=(D*P+E0)**2*Q('.740')/(1-P*P)
  K=Q('2.374')*D-E0/(2*(1-P*P))
  assert K>Q('.42') and I+J2/(4*K)<1
  print('S98zzj operator',P,r,float(I+J2/(4*K)))
a=Q(".160"); w=Q(".58")/a; v=Q("1.05")*a
assert w*(Q(".22")+w)/3>4
assert Q("2.5")*(Q(".22")+Q("2.5"))/3>Q("2.10")
assert v*v*Q("2.5")/(2*(1+v*Q("2.5")))<Q(".025")
assert Q(".069")+a*Q(".252")+Q(".018")<Q(".137")
assert Q(".812")/3+a*2/27<Q(".288")
print("a-extension log-loss and tail signs pass")
r=Q('.58')
assert Q('1.05')*(r**5+18*r**4+140*r**3+576*r*r+1248*r+1152)>(2*r**5+35*r**4+234*r**3+796*r*r+1408*r+1056)
print('R238 intermediate cutoff .58 exact')

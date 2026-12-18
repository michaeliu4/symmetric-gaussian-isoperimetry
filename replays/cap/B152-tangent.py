"""Two exact auxiliary checks for the higher-pressure rank transfer."""
import sympy as S
from math import comb
from fractions import Fraction as Q
s=S.symbols('t');R=S.Rational('1.4142');A=1+s*s;B=1-s*s;C=A+R*B;E=B+2*s
p=S.Rational
c=p('.20');g=p('.135')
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
d,x=certify(0,1)
print('R238 .20 exponential, .135 tangent',d,float(x))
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

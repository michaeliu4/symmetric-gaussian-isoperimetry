from fractions import Fraction as F
import sympy as s
q=lambda x:F(str(x))
R=q('.17')-(q('2.041')/q('1.25')**2)**3/27
assert R>q('.087')
tau=q('.240')+q('.0585')/q('1.43')-q('.0625')*q('1.05')**2
assert tau>q('.211')
assert q('.25')*q('1.05')**2/(4*R)<q('.85')
assert q('.0625')*q('1.05')**2/(4*tau)<q('.082')
assert q('1.43')**2>q('2.041')
assert q('.32')**2-q('1.041')>q('-.94')
assert q('.82')**2-q('1.041')>q('-.37')
assert (32-q('1.05')/q('.32'))/2-q('.082')*q('1.05')/q('.32')>0
# r-p lower envelope decreases through p=.82, and remains positive there.
p=s.symbols('p');E=1+s.Rational('1.05')/4*(p*p-s.Rational('1.041'))-p
assert s.diff(E,p).subs(p,s.Rational('.82'))<0
assert E.subs(p,s.Rational('.82'))>0
# Explicit factor after multiplying the Schur inequality by p^2.
A,EE,P,C,D,pp=s.symbols('A E P C D pp',positive=True)
assert s.expand(pp**2*(4*A*EE-(P+C*s.sqrt(D))**2)-(4*A*(pp**2*EE)-(pp*P+(pp**2*C)*s.sqrt(D)/pp)**2))==0
print('PASS: R, tau, c, d, physical supports, positive bracket, positive reciprocal differences, and exact C-hat/p scaling')
print('R_lower =',R)
print('tau_lower =',tau)
print('small-support r-p lower =',E.subs(p,s.Rational('.82')))

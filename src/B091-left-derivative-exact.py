# B091: exact left derivative bound for the unblended medium-pressure trial
import sympy as S
from math import comb
t,s=S.symbols('t s')
R=S.Rational
h=R('1.28')-R('.14')*s-R('.235')*s*s
f=R('.27')+R('.22')*s
p=s*s*(R('.083')+R('.043')*s+R('.054975')*s*s)
dq=(h*h+R('1.98')*s*h*S.diff(h,s))/R('98.01')
F=2*f*S.diff(f,s)-2*h*S.diff(h,s)-S.diff(p,s)-dq-R('.052')
xx=2*t/(1-t*t); rr=(1+t*t)/(1-t*t); cc=R('1.414213562373095')
G=4*xx*(2*rr+cc)/(rr**3*(rr+cc)**2)
val=S.together(F.subs(s,xx)-G); pol,den=S.fraction(val)
assert den.subs(t,0)>0
pc=S.Poly(pol,t); n=pc.degree()
for a,b in zip(['0','.075','.15','.21','.26','.32','.37'],['.075','.15','.21','.26','.32','.37','.414214']):
 a,b=R(a),R(b)
 g=S.Poly(pc.as_expr().subs(t,a+(b-a)*t),t)
 C=[sum(g.nth(i)*R(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1)]
 assert min(C)>0
 print(n,float(a),float(b),float(min(C)/den.subs(t,0)))

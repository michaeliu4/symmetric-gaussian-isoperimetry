import sympy as S
from math import comb
Q=S.Rational;r,z=S.symbols('r z')
def bc(p,a,b):
 P=S.Poly(S.expand(p.subs(r,a+(b-a)*z)),z);n=P.degree()
 return [sum(P.nth(i)*Q(comb(j,i),comb(n,i)) for i in range(j+1)) for j in range(n+1)]
# V175's discrete-node variance bridge used by G226 only; no smooth slope claim used.
U=Q(1,2)-r/3-Q('.148')*r*r*(Q(1,4)-r/5)
L=(1+2*r)/6-Q('.148')*(1+2*r+3*r*r+4*r**3)/20
P=1-Q(45**2,15**5)*(15+r*r)**3*L*U
for a,b in [(0,Q(1,2)),(Q(1,2),1)]:
 m=min(bc(P,a,b));assert m>Q('.0403');print('V175 variance',str(m),float(m))
assert 1-Q('.148')>(Q(15,16))**Q(5,2)
# Physical support cone; remove endpoint-zero factors before testing.
blend=(1-r)**2*(1+r*(Q('.18')+Q('.4')*(1-r)+Q('.3')*(1-r)**4));eta=1-blend
ratio=S.cancel(eta/r)
for a,b in [(0,Q(1,2)),(Q(1,2),1)]:
 assert min(bc(ratio-1,a,b))>=0 and min(bc(Q('1.46')-ratio,a,b))>0
print('support cone .68 eta <= j <= eta passed')
assert min(bc(S.diff(eta,r),0,Q('.09')))>0 and eta.subs(r,Q('.09'))>Q('.115')
assert min(bc(ratio-1/Q('.894'),0,Q('.09')))>0
assert min(bc(1/Q('.775')-ratio,0,Q('.09')))>0
ps=Q('.20')*(1-r)*(1-Q('.4')*(1-r)**5)
assert min(bc(S.cancel((ps-Q('.12')-Q('.16')*r)/r),0,Q('.115')))>0
print('G239 near-cone ratios and psi passed')
b=Q('.25342');assert 1/(48*(1-b*b/8))<Q('.02101')
assert Q('.437')<15*Q('.030')
print('endpoint rounding and G226 variance payment passed')
# G229's .000428 square needs more than the bare l*S>.955b statement.
# Use S_l>=1-b/8, y in [.5,.955], and concavity in b at y=.5.
lo,hi=Q('.25083'),Q('.25342')
f=lambda b:b*(Q('.25')-Q('.53125')*b)/Q('.455')
assert Q('.25')-Q('.98625')*hi>0
margin=Q('.106')*min(f(lo),f(hi))**2-Q('.000428');assert margin>0
print('G229 square clarified margin',str(margin),float(margin))
assert Q('.0026')**2/(4*Q('.000428'))<Q('.00395')
assert (Q('.409')-Q('.001633')/Q('.0292'))**2<4*Q('.157')*Q('.206')
print('G229 negative-t completion passed')
# Independent radial-operator derivation using rational logarithmic derivatives.
x,s,t,b=S.symbols('x s t b', nonzero=True)
p=1+s*s;rt=1+x*s*t
R=b/p+2*x*s/p**2
A=p/s+b*x*(s*s-1)/p-2*x*x*s/p**2
k=(-R+(1-b*s*x/p-2*s*s*x*x/p**2)*t+s**3*x*t*t/p)/rt
ls=-s*t*t/rt
lss=-t*t/rt**2
lt=-t-b-s*s*t/rt
assert S.factor(-x*x*s*s/p*(lss+ls*ls)+A*ls+1+b*R-S.diff(k,t)-k*lt)==0
assert S.factor(2*A/x-S.diff(A,x)-2*p/(x*s)-b*(s*s-1)/p)==0
print('radial ODE and differentiated cancellation passed exactly')

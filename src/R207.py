# R207. Exact four determinations, no search or domain branching.
import sympy as s
from math import comb
f=s.Rational
v=s.symbols("v")
def bern(P):
 p=s.Poly(P,v); c=p.all_coeffs()[::-1];n=p.degree()
 return [sum(c[i]*f(comb(j,i),comb(n,i)) for i in range(j+1)) for j in range(n+1)]
b=1-v;r=b*b*(1+v*(f('.18')+f('.4')*b+f('.30')*b**4));d=-r.diff(v)/f('.68')
dvec=bern(f("2.30")-d.subs(v,v*f('.32')))
assert min(dvec)>f(".011")
print("d", [int(x*100000) for x in dvec])
for l,h in [('0','.18'),('.18','.571')]:
 t=f(l)+(f(h)-f(l))*v;p=1-t*t
 G=0 if l=='0' else t-f('.18')
 g=f('1.295')*G**3
 gp=f('3.88')*G**2
 for nQ in [0,1]:
  Q=nQ*(f('.049')-t*g)
  H=f('.2175')-Q-t*g
  k=2*H-f('.047')*t**2+f('4.53')*G**3
  D=f('.0365');A=f('.25')+ f('.047')*(1-2*t*t+f('.535')*t)-4*Q/3
  B=H+p*gp
  det=k*(p*B-A*t*t-2*p*t*t*D)-A*B-p*t*t*D*D
  vec=bern(det)
  assert min(vec)>f(".0066")
  print(l,nQ,[int(x*100000) for x in vec])

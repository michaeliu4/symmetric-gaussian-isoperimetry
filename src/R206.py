from math import comb
from fractions import Fraction as F
import sympy as sy
q=sy.Symbol("q");f=sy.Rational
def B(p,l,h):
 a=sy.Poly(p,q); n=a.degree()
 if not a:return 0
 # Bernsteins from shifted power series
 t=a.compose(sy.Poly(l+(h-l)*q,q)).all_coeffs()[::-1]
 return min(sum(t[j]*f(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1))
def row(ps,l,h):
 a=[B(p,l,h) for p in ps];low=min(a)
 assert low>=0;assert low>0 or len(ps)==3 and ps[-1]==eu-e
 return low
b=1-q; r=b*b*(1+q*(f('.18')+f('.4')*b+f('.30')*b**4))
rp=-r.diff(q)/f('.68')
e=f('.2')*(2*r-1+f('.4')*r**5*(6-7*r))
eu=f('.12')+f('.6272')*q-f('2.9')*q*q
print("r",float(row([rp,e,eu-e],0,f('.32'))))
N=f('.185')*rp**2
R=f('.71')*q*(f('.65')-f('2.03')*q)/f('.03')
R0=f('.68')*q*(f('.65')-f('2.13')*q)/f('.03')
for high in [0,1]:
 a,E,B0=(f('.236'),f('.217'),f('.103')) if high else (f('.245'),f('.24'),f('.126'))
 for l,h in [(0,f('.075')),(f('.075'),f('.15')),(f('.15'),f('.185')),(f('.185'),f('.23')),(f('.23'),f('.32'))]:
  g=f('2.04') if high else (f('1.75')+4*q if h<=f('.15') else f('2.35'))
  G=f('2.4') if h<=f('.15') else f('1.76')+f('4.267')*q
  D=G*(1-2*q)-R0;C=g-N
  terms=[C,g*(1-2*q)-R,D,4*g*C*G**2*((f('.78')+f("7.94")*q)*4-G-2*R)-4*C*G**2*R**2-4*N*g*g*D**2]
  for L in [rp*f('.195'),rp*(B0+f('.096')*(1-r)+f('.646')*eu)]:
   terms.extend([4*C*(a-f('.219')*r)-L**2,2*E*C*G-L*D*g])
  print("pressure",high,float(row(terms,l,h)))
t=q; p=1-t*t
nu=f('1.225');mu=f('.04675');s=f('6.8')*(1-f('.5')*t**2-f('.125')*t**4)
for l,h in [(0,f('.18')),(f('.18'),f('.56')),(f('.56'),f('.62')),(f('.62'),f('.6864'))]:
 c=f('.33')*f('.73')**2/f('.55')**3
 g=0 if l==0 else c*(t-f('.18'))**3
 gp=0 if l==0 else g.diff(t)
 J=t*(f('.46') if l<f('.56') else (t-f('.107')))
 if l<f('.62'):
  W=f('.119') if l<f('.56') else (f('.485')*(f('.38')-t**3))
  A=f('.245')
  Y=f('1.078') if l<f('.56') else f('2.404')-f('4.956')*(t**3+f('.107')*p)
  E=f('.044')+f('.24')*Y;O=f('.78')*Y**2
 else:
  Y=f('2.404')-f('4.956')*(t**3+f('.107')*p)
  W=f('.416')*(f('.38')-t**3);A=f('.236');E=f('.217')*Y;O=f('.78')*Y**2
 E+=2*mu*t
 F=(t**3 if g!=0 else 1)
 Z=F*s
 I=4*mu*t*F+(0 if l==0 else 2*nu*g*(t+s/46))
 for case in [0,1]:
  Q=case*(f('.10')-t*g)
  H=f('.2357')-f('.006')-nu*(Q+t*g)
  k1=(H+mu*t*t)*Z
  k2=(3*H-mu*t*t)*Z+(0 if l==0 else 2*nu*g*t**2*s)
  a=sy.expand(k1*t*t+k2*p-H*Z-mu*(1-2*t*t+f('.76')*t)*Z+4*nu*Q*Z/3-A*Z+I*p**2)
  b=sy.expand(k1*p+k2*t*t+(nu*gp*Z+I*t*t-O*J*J*Z)*p)
  d=sy.expand(t*(k2-k1+I*p)+E*J*Z/2)
  k=sy.expand(k2-O*W*Z)
  b2=k*b-p*O**2*J**2*W*Z**2
  det=4*a*b2-4*p*d*d*k-W*E*E*b*Z**2-4*p*d*E*O*J*W*Z**2
  print("slot",float(l),case,float(row([k,b2,det],l,h)))
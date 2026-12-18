import sympy as S
from math import comb
q=S.Rational
u=S.symbols('u');R=1-u
cases=[('R286 lower','.229','.242','.254','lower','.695',[395906,1602626,7991721,7443140168,-11060639506,13207052530,-14786116330,10842111017,-5655599064]),('R286 mean','.2225','.25','.25083','mean','.965',[218698,875519,4375781,22541216,-20601599712,8089704059,-24313055375,17311391763,-20913425990]),('R287 mean','.217','.25','.25083','mean','.970',[406801,1628554,8139395,37557880,-20667713488,7591408004,-24853494521,17933424930,-22524189387])]
for name,a,x,b,kind,target,cs in cases:
 a,x,b,target=map(q,[a,x,b,target]);hx=R+4*x*u;ha=R+4*a*u
 p=sum(q(c,10**9)*u**i for i,c in enumerate(cs))
 H=(4*u*hx+(4*u+b*R)*R-x*R**2)*p-R**3*hx*S.diff(p,u)/4
 G=16*R*u*(4*u-target*R) if kind=='lower' else 64*u**2*(target*R-4*u)
 poly=S.Poly(G-(R*S.diff(H,u)+2*H)*ha**2,u)
 assert poly.degree()<=30
 coeff=[sum(poly.nth(j)*q(comb(i,j),comb(30,j)) for j in range(i+1)) for i in range(31)]
 minimum=min(p.subs(u,0),-H.subs(u,0),*coeff);assert minimum>0
 print(name,'antiderivative min',float(minimum))
x,v=S.symbols('x v')
poly=q('9.44')*(1+q('.215')*x)**2-(1+x)**4*(q('1.30')-x)*(q('2.2795')+q('.215')*x)
for lo,hi in zip(map(q,['0','.7','.9']),map(q,['.7','.9','1.30'])):
 p=S.Poly(S.cancel((1+v)**6*poly.subs(x,(lo+hi*v)/(1+v))),v);m=min(p.all_coeffs());assert m>q('.317')
 print('R286 .59 covariance',float(m))

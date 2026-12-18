import sympy as sp
a,b,X,Y=sp.symbols('a b X Y')
d=22;D=d*a*a+a*b-1;y=a/b;B=a*b;lam=b*b
l,sg,N,g,s,u,c,am,K,J0,J1,z,be,eta,r,rho=[sp.Rational(str(v)) for v in (.26824,.588,.657,.49,.345,.195,1.56,.278,2.076,.1532,.174,3.05,3.03,1.770,3.39,.63)]
zy=N/b
C=2*(be+z)
H=sg*(1/rho-1)
P=4+2*H+2*eta
Hv=4*z+B*(H-2)-eta*(B+2*r)
Vv=eta*(B+r)**2-2*z*z-P*a*a-J1*2*C*y/c
A1=am+c*P*y/(2*C);L1=J0+c*(z-B)**2/(2*C*y);E1=c*(be+B)**2/(2*C*y)
R1=c*(1-rho)*be**2/(2*C*y)
h=lam*g*zy*(1+u/y)**2-lam*(y-g)*(zy-y)*u**2/y**2/D
A=1-lam*(g+zy+2*u)
E=A-2*lam*(y-g); F=lam**2*zy*(y+u)**2/(g*sg)
q=lam*(2*y*(1+s)-g)/sg
R=g*(1+s)**2-(y-g)*s*s/D
ga=sp.Rational('.733')-sp.Rational('.42')*(a-sp.Rational('.2255'))-sp.Rational('4.5')*(b-l)
for p in [-Hv,-b*Vv,D*b*a*a*(K*h-A1+ga*R),a*(K*A-L1-ga),a*(K*E-E1-ga),a*(K*(E-F)-E1+R1-ga*(1+q))]:
 p=sp.Poly(sp.cancel(p).subs({a:sp.Rational('.2255')+sp.Rational('.0105')*X,b:l+sp.Rational('.00316')*Y}),X,Y)
 qlin,rlin=p.nth(1,0),p.nth(0,1)
 for (i,j),val in p.terms():
  if i+j<2 or val>=0:continue
  if i:qlin+=val
  else:rlin+=val
 print(p.degree_list(),float(p.nth(0,0)),float(qlin),float(rlin))
 assert p.nth(0,0)+min(qlin,0)+min(rlin,0)>0

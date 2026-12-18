import sympy as sp
a,b,X,Y=sp.symbols('a b X Y')
d=21;D=d*a*a+a*b-1;y=a/b;B=a*b;lam=b*b
for row in (
 (.229865,.242,0,.285,.227,1.56,.269,2.05979,.14953,.17398,3.2496,3.2158,1.763,3.626,.6893,.6919,-.70,-5.25),
 (.22885,.230,.30,.27,.22,1.30,.274,1.80892,.15113,.19733,2.486,3.40,1.573,3.102,.767,.498,-.70,-5.4)):
 l,sg,N,g,a0,a1,el,s,u,c,am,K,J0,J1,z,be,eta,r,rho,ga0,dga,dgb=map(lambda v:sp.Rational(str(v)),(.26824,.654,.657,.4902,*row))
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
 ga=ga0+dga*(a-a0)+dgb*(b-l)
 for p in [-Hv,-b*Vv,D*b*a*a*(K*h-A1+ga*R+el*(K*A-L1-ga)),a*(K*A-L1-ga),a*(K*E-E1-ga),a*(K*(E-F)-E1+R1-ga*(1+q))]:
  p=sp.Poly(sp.cancel(p).subs({a:a0+(a1-a0)*X,b:l+sp.Rational('.00316')*Y}),X,Y)
  qlin,rlin=p.nth(1,0),p.nth(0,1)
  for (i,j),val in p.terms():
   if i+j<2 or val>=0:continue
   if i:qlin+=val
   else:rlin+=val
  print(p.degree_list(),float(p.nth(0,0)),float(qlin),float(rlin),float(p.nth(0,0)+min(qlin,0)+min(rlin,0)))
  assert p.nth(0,0)+min(qlin,0)+min(rlin,0)>0

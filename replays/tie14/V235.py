import sympy as sp
a,b,X,Y=sp.symbols('a b X Y')
D=24*a*a+a*b-1
alpha=-4
beta=sp.Rational('2.56')
t=sp.Rational('1.46')
z=sp.Rational('2.43')
s=sp.Rational('.445')
c=sp.Rational('1.66')
A0=sp.Rational('.246')
t0=sp.Rational('.24')
rho=sp.Rational('.17')
eta=sp.Rational('1.43')
K0=sp.Rational('3.35')
g=sp.Rational('.4882')
N=sp.Rational('.657')
y=a/b; B=a*b; la=b*b; sg=sp.Rational('.588'); zy=N/b
K,J0,J1=(sp.Rational('2.1078'),sp.Rational('.1564'),sp.Rational('.164'))
C=2*z*(1+t)+2*alpha+2*t*beta+alpha*alpha
U=(1+t)*z*z-2*B*(z*(1+t)+alpha)+alpha**2*(D-B)+t*B**2
A0=A0+c/2*((2+4*t+2*eta)*y+alpha**2*(1-rho)**2)/C
L0=J0+c/2*U/C/y
e0=c/2*t*(beta+B)**2/C/y
Hv=4*z*(1+t)+6*alpha-B*(1+2*t)+alpha**2*(4*rho+rho**2*(B-2))-eta*(B+2*K0)
vv=alpha**2-4*alpha*B-2*(1+t)*z*z-(2+4*t+2*eta)*a*a-alpha**2*B*(2*rho+rho**2)+alpha**2*rho**2*(1+D)+eta*(B+K0)**2-J1*C*y*2/c
h=la*g*zy*(1+t0/y)**2-la*(y-g)*(zy-y)*t0**2/y**2/D
A=1-la*(g+zy+2*t0)
E=A-la*la*g*zy*(1+t0/y)**2*(y/g)**2/sg-2*la*(y-g)
q=1+la*(2*y*(1+s)-g)/sg
r=g*(1+s)**2-(y-g)*s*s/D
delta=K*h-A0
G1=K*A-L0
G2=(K*E-e0)/q
G0=-delta/r
gamma=sp.Rational('.805')-sp.Rational('.32')*(D-sp.Rational('.22'))-sp.Rational('4.8')*(b-sp.Rational('.26824'))

for poly in [-Hv,-vv*b,delta*D*b*a*a+gamma*r*D*b*a*a,(G1-gamma)*a,(K*E-e0-gamma*q)*a]:
 p=sp.Poly(sp.cancel(poly).subs({a:sp.Rational('.21985')+sp.Rational('.00915')*X,b:sp.Rational('.26824')+sp.Rational('.00316')*Y}),X,Y)
 n,m=p.degree_list()
 qlin,rlin=p.nth(1,0),p.nth(0,1)
 for (i,j),val in p.terms():
  if i+j<2 or val>=0:continue
  if i:qlin+=val
  else:rlin+=val
 print(n,m,float(p.nth(0,0)),float(qlin),float(rlin))
 assert p.nth(0,0)+min(qlin,0)+min(rlin,0)>0

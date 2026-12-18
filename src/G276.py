import sympy as sp
a,b,X,Y=sp.symbols('a b X Y')
def params(s):return tuple(map(sp.Rational,s.split()))
d=18;D=d*a*a+b*a-1;B=b*a;y=a/b;lam=b*b
l,U,a0,a1,sig,g,w=params('.26824 .2714 .239 .24099 .671 .49 .657')
m,P,nu,epY,epX,om,Cang,hc,tau,FT,dr=params('.960 .968 .285 1.25 .006 5 2.646 .585 .7 1.049 .00055')
F,hs,GG,d0,Lm,Zet,psi=params('.0944 .1175 .1687 .1357 .288 .0175 .386')
c,A,u,z,be,et,j,o=params('.420 .26976 .100 .6525 3.28 .3727 3.30 .440')
xi=b*F/(o*(1-B))
dg=lam*Zet/xi
N=1-o*(1-Lm)
r=Cang/(4*om*A)
hh=b*hc/(4*om*A)+lam*hs/xi
zz=(hh+b*nu*N)**2/(4*r)
jj=2*N**2-max((c*P**2-(1-sp.Rational('1.68')*o))**2,(2*N-1-c*m*m)**2)/sp.Rational('1.67')
K=1+c-r-o+dg*(2*psi-sp.Rational('1.703')*b*psi**2)
eps0=r*(2-B)-c*b*epY
J0=(1-o*(2-Lm)-r)*B+A*lam*(om*N*N-1-tau)+P*hh+zz+lam*GG/xi-lam*dg*psi**2
J1=(1-r)*B*m*m+A*lam*(om*jj-FT)+2*zz-c*b*epX-(2*r*B*P+2*hh+b*nu*(2*N-1))**2/(4*eps0)
C=2*(z+be)
k=c/(2*B*C)
H=4*z-2*B-et*(B+2*j)
V=et*(B+j)**2-2*z*z-(4+2*et)*a*a+H*B-J1/(k*lam)
AA=A*(1+tau*dr)+dg*psi**2+k*(4+2*et)*a*a
LL=J0+k*lam*(z-B)**2
EE=k*lam*(be+B)**2
zt=w/b
H2=lam*g*zt*(1+u/y)**2-lam*(y-g)*(zt-y)*u**2/(D*y*y)
q=1-lam*(g+zt+2*u)
qe=q-2*lam*(y-g)-w*b**3*(y+u)**2/(sig*g)
dc=K*H2-AA
lc=K*q-LL
ec=K*qe-EE
gap=D*dc+d0*(sp.Rational('.96124')*b-a)/xi
print('r, N, jj, C',float(r),float(N),float(jj),float(C))
for row in [-H,-b*eps0*V,a*ec,b*a*a*gap,b*a*a*(gap+D*lc*sp.Rational('.373'))]:
 p=sp.Poly(sp.cancel(row).subs({a:a1-(a1-a0)*X,b:l+(U-l)*Y}),X,Y)
 qlin,rlin=p.nth(1,0),p.nth(0,1)
 for (i,j),val in p.terms():
  if i+j<2 or val>=0:continue
  if i:qlin+=val
  else:rlin+=val
 margin=p.nth(0,0)+min(qlin,0)+min(rlin,0)
 print(p.degree_list(),float(p.nth(0,0)),float(qlin),float(rlin),int(margin*10**9))

 assert margin>0

import sympy as sp
a,b,X,Y=sp.symbols('a b X Y')
def params(s):return tuple(map(sp.Rational,s.split()))
d=19;D=d*a*a+b*a-1;B=b*a;y=a/b;lam=b*b
l,U,a0,a1,sig,g,N=params('.26824 .2714 .23683 .252 .66 .4895 .657')
m,P,nu,epY,epX,om,Cang,hc,tau,FT,dr=params('.950 .968 .344 1.29 .013 4.997 2.69 .594 .65 .96 .0011')
c,A,s,u,z,be,et,j,p,ga0,al,tw,rho,gas,gab=params('1.66037 .268394 .18889 .16300 2.57905 3.27086 1.93979 3.60401 .13269 1.07112 -3.93243 1.71107 .16181 -3.6 -5.25')
ga=ga0+gas*(a-a0)+gab*(b-l)
r=Cang/(4*om*A)
hh=b*hc/(4*om*A)
zz=(hh+b*nu)**2/(4*r)
jj=2-(c*P**2-1)**2/sp.Rational('1.66')
K=1+c-r
eps0=r*(2-B)-c*b*epY
J0=(1-r)*B+A*lam*(om-1-tau)+P*hh+zz
J1=(1-r)*B*m*m+A*lam*(om*jj-FT)+2*zz-c*b*epX-(2*r*B*P+2*hh+b*nu)**2/(4*eps0)
C=2*z*(1+tw)+2*al+2*tw*be+al**2
k=c/(2*B*C)
H=4*z*(1+tw)+6*al-B*(1+2*tw)+al**2*(4*rho+rho**2*(B-2))-et*(B+2*j)-2*sig*p*tw/a
V=al**2-4*al*B-2*(1+tw)*z*z-(2+4*tw+2*et)*a*a-al**2*B*(2*rho+rho**2)+al**2*rho**2*(1+D)+et*(B+j)**2-J1/(k*lam)
AA=A*(1+tau*dr)+k*((2+4*tw+2*et)*a*a+2*sig*p*tw*b+al**2*(1-rho)**2*B)
LL=J0+k*lam*((1+tw)*z*z-2*B*(z*(1+tw)+al)+al**2*(D-B)+tw*B*B)
EE=k*lam*tw*(be+B)**2
xi=sp.Rational('1.3099')*(a0/a)**2
ud=K*y*xi/(4*k*et*(B+j))
gain=lam*(K*y*xi/2-k*et*(2*ud*B+ud**2*b*N))
H+=K*y*xi**2/(4*k)
V-=B*K*y*xi**2/(4*k)
zt=N/b
H2=lam*g*zt*(1+u/y)**2-lam*(y-g)*(zt-y)*u**2/(D*y*y)
q=1-lam*(g+zt+2*u)
dd=lam*g*zt*(1+u/y)**2*a*a
R=g*(1+s)**2-(y-g)*s*s/D
dc=K*H2-AA+ga*R
lc=gain+K*q-LL-ga
ec=gain+K*(q-2*lam*(y-g))-EE-ga
cost=k*sig*p*p*tw+K*dd
pp=2*k*sig*tw*p*(be+B)
G=g*b
corr=lam/sig*(pp/G-cost/G**2+ga*(G-2*a*(1+s))/b)
print('K,C',float(K),float(C))
for row in [-a*a*H,-a*b*eps0*V,D*b*a*a*dc,a*(B+j)**2*lc,a*(B+j)**2*ec,a*b*(B+j)**2*(ec+corr)]:
 p=sp.Poly(sp.cancel(row).subs({a:a0+(a1-a0)*X,b:l+(U-l)*Y}),X,Y)
 qlin,rlin=p.nth(1,0),p.nth(0,1)
 for (i,j),val in p.terms():
  if i+j<2 or val>=0:continue
  if i:qlin+=val
  else:rlin+=val
 margin=p.nth(0,0)+min(qlin,0)+min(rlin,0)
 print(p.degree_list(),float(p.nth(0,0)),float(qlin),float(rlin),int(margin*10**9))
 assert margin>0
print('pp',float(pp.subs({a:a0,b:l})),float(pp.subs({a:a1,b:U})))
print('cost',float(cost.subs({a:a0,b:l})),float(cost.subs({a:a1,b:U})))
print('low k',float(k.subs({a:a1,b:U})),float(k.subs({a:a0,b:l})))
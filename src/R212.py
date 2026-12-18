from sympy.polys.rings import ring
from sympy import QQ, integer_nthroot
from math import comb
R,v=ring('v',QQ)
f=lambda x:QQ(str(x))
def B(p,N=0):
 p=R(p); c,p=p.clear_denoms()
 n=max(N,p.degree())
 return min(QQ(sum(comb(n-i,k-i)*int(p[(i,)]) for i in range(k+1) if (i,) in p),c*comb(n,k)) for k in range(n+1))
def pw(x,m,n):
 M=10**12
 y=(x**m)*(M**n)
 a=int(integer_nthroot(int(y.numerator)//int(y.denominator),n)[0])
 return QQ(a,M),QQ(a+1,M)
s0=list(map(f,[1.14,1.18,1.23,1.29,1.36,1.44,1.55]))
ns=[f(1.054)+QQ(3,7)*f(.025),*map(f,[1.079,1.13,1.175,1.208,1.225,1.225])]
mu=f(.04675)
T=f(.687); x=f(.417); Qm=f(.095)
def price(s,df,j):
 u=1/s; b=f(.262);th=b*T/(1-b*T*s)
 x0,x1=pw(u,91,50);y0,y1=pw(u,17,5)
 sh0,sh1=pw(f(1.18)*u,91,50)
 c4=(f(.65)**2-f(.57)**2)/f(1.82)
 P0=f(.429)/f(1.82)
 p=P0+f(.20954)*x0-f(.2604)*y1+df*u*u+(not j)*c4*(sh0-1)
 pp=P0+f(.20956)*x1-f(.26038)*y0+(not j)*c4*(sh1-1)
 A0=f(.0065)-f(.82)*pp-df*u*u+f(.06)*f(.623)**2*y0
 A1=A0-th*f(.623)**2*u**2*pw(u,2,5)[1]
 return p,A0,A1
def test(t,l,nu,nd,U,pp,A0,A1,case,bias):
 p=1-t*t; S=f('6.8')*(1-f('.5')*t**2)
 c=f('.33')*f('.73')**2/f('.55')**3
 g=0 if l==0 else c*(t-f('.18'))**3
 gp=0 if l==0 else 3*c*(t-f('.18'))**2
 Z=S if l==0 else t**3*S
 I=4*mu*t*(1 if not l else t**3)+(0 if not l else 2*nu*g*(t+S/46))
 Q=case*(Qm-t*g)
 H=pp-f(.006)-nu*(Q+t*g)
 k1=(H+mu*t*t)*Z
 k2=(3*H-mu*t*t)*Z+(0 if not l else 2*nu*g*t*t*S)
 gamma=2*nu-(4*nu+nd)**2/(24*nu)
 al=A0+(A1-A0)*t/T
 a=k1*t*t+k2*p+(-H-mu*(1-2*t*t+2*t*x)+gamma*Q+al-bias-U*f(1.141)-f(.0024))*Z+I*p**2
 b=k1*p+k2*t*t+(nu*gp*Z+I*t*t)*p
 d=t*(k2-k1+I*p)*p+(mu*t*t*(t-f(.38))-nd*g*p/2-U*(f(.96)*t-f(.239))/2)*Z
 det=p*a*b-d**2
 return B(det,70)
for idx in range(6):
 a,b=s0[idx:idx+2];j=idx>0;U=f(.027)*j
 slope=(ns[idx+1]-ns[idx])/(b-a)
 bias=f(2.2)*(b-a)**2/8
 for l,h in [(0,f(.18)),(f(.18),T)]:
  res=min(test(l+(h-l)*v,l,ns[i],s0[i]*slope,U,*price(s0[i],df,j),case,bias) for i in [idx,idx+1] for df in map(f,[-.083478,-.075688]) for case in [0,1])
  assert res>QQ(13,10**7)
  print(idx,float(l),float(res))

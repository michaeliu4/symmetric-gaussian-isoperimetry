from math import comb
from fractions import Fraction as Q
from sympy import Poly,symbols
def q(x):return Q(str(x))
z=symbols('z')
def vals(f,l,r):
 P=Poly(f,z);d=P.degree()
 p=[sum(comb(j,i)*Q(P.nth(j))*(r-l)**i*l**(j-i) for j in range(i,d+1)) for i in range(d+1)]
 a=[sum(p[j]*Q(comb(i,j),comb(d,j)) for j in range(i+1)) for i in range(d+1)]
 return d,a
def go(data,n0):
 a0,A,b,P,m0,c,q0,X,K,M,rho,L,xi,v,n=map(q,data)
 R=1/(1+xi)
 C=c*c*(1+xi*xi/q0)*R**2/rho
 g=m0*(1+2*z*z)
 d=M*M-rho*z*z
 r=(v+(1-z*z*(1-P*P/4))/v+P*z)/2
 mn=[1,1,1,1]
 for i,(x,y) in enumerate(zip([q(.148),X*a0],[X*a0,n])):
  a1=a0 if i<1 else z/X
  h=r*z/a0-g if i<1 else r*X-g
  for a in (A,a1):
   for b_ in (P,b):
    t=a*b_
    D=1-z*z+t*g
    u=R-K*t
    W=u*g-K*(1-z*z)
    C0=(a*a*D*D-C)*d-a*a*W*W
    B=(2*t*D-L)*d-2*u*W
    E=(t*t*d-u*u)*h+L*d
    for j,f in enumerate([h,C0,E,4*C0*E-a*a*h*B*B]):
     degree,co=vals(f,x,y)
     mn[j]=min(mn[j],min(co))
     if min(co)<=0: print('bad',n0,i,j,b_,a,degree,float(min(co)))
 print(n0,[float(t) for t in mn])
 assert min(mn)>0
go([.2864,.3329,.33492,.34098,.481,.152,.00535,1.904,1.375,1.05,1.18,1.18,.022,.805,.60],9)
go([.2755,.3159,.31766,.32285,.483,.1283,.004,1.885,1.350,.990,1.18,1.36,.022,.828,.571],10)

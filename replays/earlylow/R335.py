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
def run(data,Y,sect):
 a0,A,n,w,q0,m,M,c,b,B=map(q,data);M=M*A; ml=b/(2+B*A+2*q0)
 gamma,lam,f,h,u,r=map(q,Y)
 def low(a):
  return (ml*(1+2*z)*(1-gamma)+gamma*z/w if sect else (ml*(1-gamma)+gamma*m*a)*(1+2*z))
 s=f+h if sect else 1
 xi2=1-h*h if sect else 0
 beta=(s*s+xi2+f*f/q0)*c*c/(4*lam)
 pnum=M-low(a0)
 pden=(1-z+b*M)*(1-z+b*low(a0))
 W=u*pden-beta*B*B*pnum
 assert min(vals(W,0,n)[1])>0
 print('key',h,'beta',float(beta),'mintop',float(min(vals(W,0,n)[1])))
 for endpoint in [True,False]:
  a= A-2*q0/q(.420 if n==q(.36) else .376) if endpoint else A
  beta=((1 if endpoint else 0)+f*f/q0)*c*c/(4*lam)
  W=u*pden-beta*B*B*pnum
  assert min(vals(W,0,n)[1])>0
  alpha=0 if sect else a*(1-f)*h
  D=1-z+B*low(a);H=1-z+b*low(a)
  G=s*low(a)*H**2-(alpha+lam*z)*D*H**2-beta*D
  for tau in [q(.26),q(.54)]:
   R=(s*(1-z)+2*beta*tau-u)**2+xi2*(1-z-r)**2
   F=G*(4*W)-pnum*R*D*H**2
   d,v=vals(F,0,n)
   if not sect:
    v=vals(F,0,q(.075))[1]+vals(F,q(.075),n)[1]
   assert d==6 and min(v)>0
   print(a,tau,d,"min *10^7 floor",(min(v)*10**7)//1)
data=[(.2864,.3329,.36,.73,.00535,.481,1.785,.152,.33492,.34098),(.2755,.3159,.325,.67,.004,.483,1.778,.1283,.31766,.32285)]
for row,pair in zip(data,[(0,.430,.024,.45,.970,1),(0,.415,.023,.46,.970,1)]):
 run(row,pair,False)
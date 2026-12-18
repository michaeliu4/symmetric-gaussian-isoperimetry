from sympy import symbols, Rational as Q, Poly
from math import comb
l=symbols("l")
q=lambda x:Q(str(x))
C,b,S,V,A,D,E,F,K,H,J,R=map(q,[".2401",".0484","2.608",".379",".745",".451",".463","1.417","2.102",".287",".295","1.168"])
U=q(".24")+q(".19")*l+q(".15")*l*l
p=q(".09")+q(".45")*l-q(".32")*l*l
d=V-C*F*l**2*U
n=V*p-b*S*l**2*U
v=(1-b*l)**2*p*d**2*U-(1+p)*(n*C*d*(A+D*l**2*U)+b*l*(K+H*l)*d**2*U+l**2*U*(n*C*E+b*J*d)**2/(4*b*R))
def bern(f,x,y):
 P=Poly(f,l);degree=P.degree()
 t=Poly(P.as_expr().subs(l,x+(y-x)*l),l)
 return min(sum(t.nth(k)*Q(comb(j,k),comb(degree,k)) for k in range(j+1)) for j in range(degree+1))
for lo,hi in zip(map(q,[0,.1,.25,.4,.55,.7,.8]),map(q,[.1,.25,.4,.55,.7,.8,.9])):
 s=[bern(z,lo,hi) for z in [p,d,n,p*d-n,v]]
 assert min(s[:3])>0 and s[3]>=0 and s[4]>0
 print(float(lo),float(hi),*[float(z) for z in s])

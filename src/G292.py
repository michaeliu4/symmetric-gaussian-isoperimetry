from sympy import symbols, Rational as r, Poly, cancel
k=symbols("k")
a,b,H,D,rho,C,m,al,w0,P,B=[r(i) for i in ".518 .38 .288 47 1.0145 .041 .50 .065 2.35 .03675 .000288".split()]
w=1-a
U=1-w*k
Z=(1-k)*(1+(2*a-1)*k)/a**2
z=k*k+(1-al)*Z
S=r(".18")
J=k*k-k*b*S
q=Z*D/(D-Z*w*w*(D-1))
R=a*a/U
s=w*k/D
c=J/D-q*s*s
sig=m-k*b/S/D-2*q*R*s
p=w0+q*R*R
T=r(".045")-r(".019")*k
f0=sig*T+c-P+B*z/T-w0*(T-C)**2-q*R*R*T*T
f1=sig-B*z/T**2-2*w0*(T-C)-2*q*R*R*T
f2=B*z/(H*T)**2-p
K=(D-Z*w*w*(D-1))*U**2*T**2
F,G,H0=[Poly(cancel(K*f),k,domain="QQ") for f in (f0,f1,f2)]
from math import comb
def coeff(g,s,N):
 h=g.shift(r(1,2))
 return [sum(h.nth(i)*s**i*comb(j,i)/comb(N,i) for i in range(j+1)) for j in range(N+1)]

for s in [r(1,2),-r(1,2)]:
 rows=list(zip(*[coeff(f,s,8) for f in [F,G,H0]]))
 print("d",s,"min c",float(min(c for a,b,c in rows)))
 print([int((4*a*c-b*b)*10**9) for a,b,c in rows])

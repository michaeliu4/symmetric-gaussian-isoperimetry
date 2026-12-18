import sympy as sp
from math import factorial,comb
r=sp.Rational
t=sp.Symbol('t')
def check(F,n):
 B=sp.Poly(sp.cancel(F),t)
 assert B.degree()<=n
 C=[sum(B.nth(k)*comb(i,k)/comb(n,k) for k in range(i+1)) for i in range(n+1)]
 print("degree",n,"minimum",min(C),float(min(C)))
 assert min(C)>0
A=r(".724"); D=r(".778"); L=r(".099"); U=r(".164")
a=r("1.44"); c=r("1.73"); b=r(".2591"); B=r(".26195"); E=r(".020")
lam=1-D**2+c**-2
assert (D+B/a)/lam+D*(D+B/a)**2/lam**2 < 5/D
v=(A+B/a)**2/2/(1-A**2+c**-2)
p=U/A
Ci=2*r(".440355")/(a*A**5)*sum(v**j/factorial(j)*(2 if j==12 else 1) for j in range(13))
Ci*=sum((j+1)*p**j/(j+4) for j in range(10))+p**10/(1-p)+E/(A-U)**2/(1-p)**2
print("inward",float(Ci));assert v<1 and Ci<r("2.459")
def bb(coeff):
 return sum(comb(5,i)*t**i*(1-t)**(5-i)*w for i,w in enumerate(coeff))/100000
P=bb([111234,83471,76685,74391,78739,99770])
Q=bb([30988,39964,73733,184427,372300,1232819])
d=1-t; h=1+t/2
def adj(f):return ((2+b/c)*d+3*t/c**2-2*d**2/h+d**2/3)*f-d**3*sp.diff(f,t)/3
check(h*(adj(P)-1),12)
check(h*((d+3*A*t)*(d+3*L*t)**2*adj(Q)-P*d*(3*t)**3),12)
Co=4*r(".700881")*Q.subs(t,0)/a
print("outward",float(Co));assert Co<r(".604")
g=r(".33")*(r(".73")/A)**2*((A-r(".18"))/r(".55"))**3
Cj=b*r("1.225")*g*D*(1-D**2)/(D-L)
s=a+(c-a)*t
assert (r("1.28")-r(".35")*c*(1-c/8))**10*a**7>r(".89")**10
F=(b*r(".89"))**2*s**2*(1+r(".6")*(s-1)-r(".12")*(s-1)**2)
Y=(1-b*s*A)*(1-b*s*L)**2
check(F+Y*(Cj*s**3-r(".04675")*s**4-r(".14")),7)
K0=D**2-(D-U)*(3*D-U)/4
K1=(3*A-U)**2/4/(A-U)**2
assert K0<r(".273") and K1<r("3.215")
assert (r("2.459") + r(".604") - r(".14"))*(r(".273")+r("3.215")*E)<r("1.20")-8*E
print("combined",float((Ci+Co-r(".14"))*(K0+K1*E)),float(r("1.20")-8*E))

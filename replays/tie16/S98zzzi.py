from fractions import Fraction as Q
def f(x): return Q(str(x))
hh=Q(4,5)**4
def mono(L0,L1,p0,p1):
    if p0**2>uT+L1: return ('empty',)
    l,u=max(0,L0),max(0,L1); om,op=1-hh*u**4,1-hh*l**4
    r=1+min(H0*L0,H1*L0)/4; R=1+max(H0*L1,H1*L1)/4
    p,P=p0,min(p1,f(1.318))
    D=uT+L1-p*p
    j=f(.25) if p>=f(1.156) else f(.17)
    if L1<=0 and D<f(.05):j=f(.25)
    if L1<=0 and D<f(.015):j=f(.45)
    if L1>0 and P<f(1.05):j=f(.12)
    if p>f(1.24):j=f(.42)
    A0=f(.17)+f(.498)*min(0,L1)**2-f(.0747)*min(0,L1)**4-j*P**4*D/r**6
    if A0<=0: return (A0,)
    c=H1**2/(4*A0)
    d=f(.01606)/(f(.2865)+f(.0526)/P-f(.01606)/j-(f(.103)*max(f(1.237)-p*p,0)+f(.049)*L1-f(.214)*L1**2+f(.263)*L0**4 if L0<0 else 0))
    E,F=2*(f(.90)-1/r**2),2*(f(.90)-1/R**2)
    a=f(1.15)+min(E*p**2,E*P**2)-c/H1**2*max(E**2,F**2)*P**4-d*f(.90)**2*P**6*f(2.33)**2
    if a<=0:return (a,)
    Z=(1+R/p)/(2*r*r); z=(1+r/P)/(2*R**2)
    T=2/p+2*P/r/(P+r); t=2/P+2*p/R/(p+R)
    X=D/(4*a)
    c0=max(abs(f(.68)*om*r**3-f(.225)*H1**2*(1+R+R**2)),abs(f(.68)*op*R**3-f(.225)*H0**2*(1+r+r**2)))
    bh=f(40.533)-H1/p; bl=f(8.93)+(2*H1*(uT-1))/p
    def W(l): return l*l*(l*(bh*l-bl)-20*(uT-1))
    def Wp(l): return l*(4*bh*l*l-3*bl*l-40*(uT-1))
    W0=min(W(l),W(u),W(l)+(u-l)*Wp(l)/4,W(u)-(u-l)*Wp(u)/4,W(l)+(u-l)*Wp(l)/2+(u-l)**2*(12*bh*l*l-6*bl*l-40*(uT-1))/12)
    G=f(.17)*p*om*f(.47836)-f(.041)+f(.17)*hh*min(p*p*W0,P*P*W0)
    y=f(.85)*(f(39.00)-H1/p)-D*T*T*(c+d*P**2*f(2.91)**2+f(.85)*H1**2/4)
    H=max(abs(-f(.34)*H1*P*op/z+f(6.8)*hh*p**3*r**2*l*l*l),abs(-f(.34)*H0*p*om/Z+f(6.8)*hh*P**3*R**2*u*u*u))
    Emin=(f(.90)*H0)-f(.68)*max(L1*om,L1*op)
    Emax=f(.90)*H1-f(.68)*min(L0*om,L0*op)
    Z0=-(2*H1)/p+(f(.85)*H0)*t-Emax*(P*P+P*R+R*R)/z-2*c*max(0,F)*T*P**2-2*d*f(.90)*P**4*T
    Z1=-(2*H0)/P+f(.85)*H1*T-Emin*(p*p+p*r+r*r)/Z-2*c*min(0,E)*T*P**2
    c1=max(abs(Z0),abs(Z1))
    v=y-X*c1**2;g=G-X*c0**2;det=4*g*v-(H+2*X*c0*c1)**2
    if L1>0 and L0>=0 and P<r and v>0:
        zL=z*(r-P)/L1
        fr=v-(H+2*X*c0*c1)/zL+min(g,0)/(zL**2)
        if fr>0:return a,fr,v,fr
    return a,g,v,det
def rec(a,b,c,d,depth=0):
    vals=mono(a,b,c,d)
    if vals[0]=='empty':return
    if len(vals)==4 and min(vals)>0:
        good.append((a,b,c,d,*vals))
        return
    assert depth < 24, tuple(map(float,(a,b,c,d,*vals)))
    if b-a>2*(d-c):
        rec(a,(a+b)/2,c,d,depth+1);rec((a+b)/2,b,c,d,depth+1)
    else:
        rec(a,b,c,(c+d)/2,depth+1);rec(a,b,(c+d)/2,d,depth+1)
for H0,H1,uT in [(f(1.107),f(1.114),f(1.237)),(f(1.114),f(1.12),f(1.237)),(f(1.12),f(1.126),f(1.235)),(f(1.126),f(1.13),f(1.223)),(f(1.13),f(1.14),f(1.214)),(f(1.14),f(1.15),f(1.193)),(f(1.15),f(1.16),f(1.173)),(f(1.16),f(1.17),f(1.154)),(f(1.17),f(1.18),f(1.134)),(f(1.18),f(1.2),f(1.116)),(f(1.2),f(1.208),f(1.08))]:
  for a,b in [(-.41,-.28),(-.28,0),(0,.38),(.38,.4),(.4,.50)]:
    good=[];rec(f(a),f(b),f(1.015 if a>=.38 else (.91 if a==-.41 else .82)),f(1.15 if a==.4 else 1.318));print(len(good))
    if good: print([float(min(v[j] for v in good)) for j in range(4,8)])


from fractions import Fraction as Q
def f(x):return Q(str(x))
# Exact bivariate Bernstein check on the tail L >= 5/4, p <= 1.
# At (s,p) the cleared polynomial has degrees <=14,10.
from math import comb
def value(s,p):
    r=s+f(.27675);r1=s+f(.302);m=f(3.877)-f(2.90)*s**2/r1**2
    d=1+s*(f(1.237)-p*p);rt=(d+C*C*s)/(2*C)
    t=f(.256)*p+f(.0526)
    val=(f(8.287)-f(.257)/p)*(s*(1-p*p*s*s/r**2))**2 + p**4*((f(6.63)-f(.284)/p)-f(.68)*s*d) - f(.041)*p*p
    val-=f(1.752)*s*rt+f(.136)*p*d*s/t
    val-=(f(1.460)*p**4*d*s**7/r**6 + f(2.779)*p*p*m*s*rt+p**6*m*m*s*s)/f(4.6)
    return p*val*t*r**6*r1**4
def mat(n):
    # Evaluation inverse of Bernstein basis at i/n
    a=[[Q(comb(n,j)*i**j*(n-i)**(n-j),n**n) for j in range(n+1)]+[Q(i==j) for j in range(n+1)] for i in range(n+1)]
    for i in range(n+1):
        c=a[i][i];assert c!=0
        a[i]=[v/c for v in a[i]]
        for k in range(n+1):
            if k!=i:
                m=a[k][i]
                a[k]=[x-m*y for x,y in zip(a[k],a[i])]
    return [r[n+1:] for r in a]
def mm(A,B):
    return [[sum(x*y for x,y in zip(r,s)) for s in B] for r in A]
for a,b,C in [(0,f(.15),3),(f(.15),f(.45),2),(f(.45),Q(4,5),f(1.5))]:
 m=min(map(min,mm(mm(mat(10),[[value(a+(b-a)*Q(i,14),f(.279)+f(.721)*Q(j,10)) for j in range(11)] for i in range(15)]),mat(14))))
 print(m, float(m)); assert m>0

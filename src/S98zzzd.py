from fractions import Fraction as Q
def f(x): return Q(str(x))
def mono(L0,L1,p0,p1):
    if p0**2>f(1.12)+L1: return ('empty',)
    l,u=max(0,L0),max(0,L1); om,op=1-u**4,1-l**4
    r=1+min(f(1.03)*L0,f(1.108)*L0)/4; R=1+max(f(1.03)*L1,f(1.108)*L1)/4
    p,P=p0,min(p1,f(1.273))
    D=f(1.12)+L1-p*p
    j=f(.25) if p>=f(1.12) else f(.17)
    if L1<=0 and D<f(.05):j=f(.25)
    if L1>0 and P<f(1.05):j=f(.12)
    A0=f(.17)-j*P**4*D/r**6
    if A0<=0: return (A0,)
    c=f(1.228)/(4*A0)
    d=f(.01606)/(f(.2533)+f(.0573)/P-f(.01606)/j)
    E,F=2*(f(.88)-1/r**2),2*(f(.88)-1/R**2)
    a=f(1.15)+min(E*p**2,E*P**2)-c/f(1.228)*max(E**2,F**2)*P**4-d*f(.88)**2*P**6*f(2.331)**2
    if a<=0:return (a,)
    Z=(1+R/p)/(2*r*r); z=(1+r/P)/(2*R**2)
    T=2/p+2*P/r/(P+r); t=2/P+2*p/R/(p+R)
    X=D/(4*a)
    c0=max(abs(f(.68)*om*r**3-f(.22)*f(1.108)**2*(1+R+R**2)),abs(f(.68)*op*R**3-f(.22)*f(1.03)**2*(1+r+r**2)))
    bh=f(35.26)-f(1.108)/p; bl=f(9.7)+f(.266)/p
    def W(l): return l*l*(l*(bh*l-bl)-f(2.4))
    def Wp(l): return l*(4*bh*l*l-3*bl*l-f(4.8))
    W0=min(W(l),W(u),W(l)+(u-l)*Wp(l)/4,W(u)-(u-l)*Wp(u)/4,W(l)+(u-l)*Wp(l)/2+(u-l)**2*(12*bh*l*l-6*bl*l-f(4.8))/12)
    G=f(.17)*p*om*f(.49416)-f(.017)+f(.17)*min(p*p*W0,P*P*W0)
    y=f(.85)*(f(33.94)-f(1.108)/p)-D*T*T*(c+d*P**2*f(2.56)**2+f(.85)*f(1.228)/4)
    H=max(abs(-f(.34)*f(1.108)*P*op/z+f(6.8)*p**3*r**2*l*l*l),abs(-f(.34)*f(1.03)*p*om/Z+f(6.8)*P**3*R**2*u*u*u))
    Emin=f(.9064)-f(.68)*max(L1*om,L1*op)
    Emax=f(.97504)-f(.68)*min(L0*om,L0*op)
    Z0=-f(2.216)/p+f(.8755)*t-Emax*(P*P+P*R+R*R)/z-2*c*max(0,F)*T*P**2-2*d*f(.88)*P**4*T
    Z1=-f(2.06)/P+f(.9418)*T-Emin*(p*p+p*r+r*r)/Z-2*c*min(0,E)*T*P**2
    c1=max(abs(Z0),abs(Z1))
    v=y-X*c1**2;g=G-X*c0**2;det=4*g*v-(H+2*X*c0*c1)**2
    return a,g,v,det
def rec(a,b,c,d,depth=0):
    vals=mono(a,b,c,d)
    if vals[0]=='empty':return
    if len(vals)==4 and min(vals)>0:
        good.append((a,b,c,d,*vals))
        return
    assert depth < 22, tuple(map(float,(a,b,c,d,*vals)))
    if b-a>2*(d-c):
        rec(a,(a+b)/2,c,d,depth+1);rec((a+b)/2,b,c,d,depth+1)
    else:
        rec(a,b,c,(c+d)/2,depth+1);rec(a,b,(c+d)/2,d,depth+1)
for a,b in [(-.45,0),(0,.38),(.38,.5)]:
    good=[];rec(f(a),f(b),f(.965 if a==.38 else .82),f(1.273));print(len(good))
    if good: print([float(min(v[j] for v in good)) for j in range(4,8)])
from fractions import Fraction as Q
def f(x):return Q(str(x))
# Exact bivariate Bernstein check on the tail L >= 1, p <= 1.
# At (s,p) the cleared polynomial has degrees <=14,9.
from math import comb
def value(s,p):
    r=s+f(.25);r1=s+f(.277);m=f(3.522)-f(2.56)*s**2/r1**2
    d=1+s*(f(1.12)-p*p);rt=(d+C*C*s)/(2*C)
    t=f(.2131)*p+f(.0573)
    val=f(6.42)*(s*(1-p*p*s*s/r**2))**2 + p**4*(f(4.99)-f(.68)*s*d) - f(.017)*p*p
    val-=f(1.419)*s*rt+f(.1053)*p*d*s/t
    val-=(f(1.228)*p**4*d*s**7/r**6 + f(2.549)*p*p*m*s*rt+p**6*m*m*s*s)/f(4.6)
    return val*t*r**6*r1**4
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
for a,b,C in [(0,f(.15),3),(f(.15),f(.45),2),(f(.45),1,f(1.5))]:
 m=min(map(min,mm(mm(mat(9),[[value(a+(b-a)*Q(i,14),f(.30)+f(.70)*Q(j,9)) for j in range(10)] for i in range(15)]),mat(14))))
 print(m, float(m)); assert m>0
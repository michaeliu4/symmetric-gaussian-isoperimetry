from fractions import Fraction as Q
def f(x): return Q(str(x))
hh=Q(5,6)**4
def mono(L0,L1,p0,p1,gam,jj=None,chi=None):
    if p0**2>uT+L1: return ('empty',)
    l,u=max(0,L0),max(0,L1); om,op=1-hh*u**4,1-hh*l**4
    r=1+min(H0*L0,H1*L0)/4; R=1+max(H0*L1,H1*L1)/4
    p,P=p0,min(p1,f(1.336))
    D=uT+L1-p*p
    j=f(.25) if p>=f(1.156) else f(.17)
    if L1<=0 and D<f(.10):j=f(.33)
    if L1<=0 and D<f(.04):j=f(.50)
    if L1>0 and P<f(1.05):j=f(.12)
    if p>f(1.24):j=f(.42)
    if jj is not None:j=jj
    A0=f(.17)+f(.581)*min(0,L1)**2-f(.10168)*min(0,L1)**4-j*P**4*D/r**6
    if A0<=0: return (A0,)
    c=H1**2/(4*A0)
    xA=max(0,-L1);xB=max(0,-L0)
    d=f(.01606)/(f(.2599)+f(.05)/P-f(.01606)/j+f(.2905)*(f(.92)*xA**2-f(1.2243)*xB**4)
       -(f(1.162)*f(.04727)*(1-f(.35)*xA**2)*(2*D+H1*xB*max(0,1-p)) if L0<0 else 0))
    assert d>0
    E,F=2*(f(0.9)-1/r**2),2*(f(0.9)-1/R**2)
    a=f(1.15)+min(E*p**2,E*P**2)-c/H1**2*max(E**2,F**2)*P**4-d*f(0.9)**2*P**6/gam
    if a<=0 and (L1>0 or p<=R):return (a,)
    Z=(1+R/p)/(2*r*r); z=(1+r/P)/(2*R**2)
    T=2/p+2*P/r/(P+r); t=2/P+2*p/R/(p+R)
    X=D/(4*a) if a>0 else 0
    c0=max(abs(f(.68)*om*r**3-f(.225)*H1**2*(1+R+R**2)),abs(f(.68)*op*R**3-f(.225)*H0**2*(1+r+r**2)))
    c0hi=f(.68)*op*R**3-f(.225)*H0**2*(1+r+r**2)
    bh=max(f(42.31),2*H0**2/f(.25342)**2)+f(1.25)*H0**2-H1/p; bl=20-10*H0+(2*H1*(uT-1))/p
    def W(l): return l*l*(l*(bh*l-bl)-20*(uT-1))
    def Wp(l): return l*(4*bh*l*l-3*bl*l-40*(uT-1))
    W0=min(W(l),W(u),W(l)+(u-l)*Wp(l)/4,W(u)-(u-l)*Wp(u)/4,W(l)+(u-l)*Wp(l)/2+(u-l)**2*(12*bh*l*l-6*bl*l-40*(uT-1))/12)
    G=f(.17)*p*om*H1*(1-H1/2)-f(.04)+f(.17)*hh*min(p*p*W0,P*P*W0)
    y=f(.85)*(max(f(42.31),2*H0**2/f(.25342)**2)-H1/p)-D*T*T*(c+d*P**2*gam+f(.85)*H1**2/4)
    H=max(abs(-f(.34)*H1*P*op/z+f(6.8)*hh*p**3*r**2*l*l*l),abs(-f(.34)*H0*p*om/Z+f(6.8)*hh*P**3*R**2*u*u*u))
    hhi=-f(.34)*H0*p*om/Z+f(6.8)*hh*P**3*R**2*u*u*u
    Emin=(f(0.9)*H0)-f(.68)*max(L1*om,L1*op)
    Emax=f(0.9)*H1-f(.68)*min(L0*om,L0*op)
    Z0=-(2*H1)/p+(f(.85)*H0)*t-Emax*(P*P+P*R+R*R)/z-2*c*max(0,F)*T*P**2-2*d*f(0.9)*P**4*T
    Z1=-(2*H0)/P+f(.85)*H1*T-Emin*(p*p+p*r+r*r)/Z-2*c*min(0,E)*T*P**2
    c1=max(abs(Z0),abs(Z1))
    if chi is not None and L1<=0 and L0<0 and p>R and D<f(.13):
        zm=z*(p-R);rL=(-L0)/zm
        g0=f(1.673)-H1/(2*p);g1=f(1.673)-H0/(2*P)
        for chi in [chi]:
            ap=a+chi*p**2
            if ap<=0 or A0<=chi*D:continue
            ex=(chi*g0*g0-chi*A0/(A0-chi*D)*f(1.505)**2)*D
            fp=y+min(G,0)*rL**2-H*rL+ex/zm**2-D*(c1+c0*rL+2*chi*P*g1/zm)**2/(4*ap)
            if fp>0:return ap,fp,fp,fp
    if chi is not None:return (-1,)
    if a<=0:return (a,)
    v=y-X*c1**2;g=G-X*c0**2;det=4*g*v-(H+2*X*c0*c1)**2
    if L0>=0 and P<=r and c0hi<=0 and Z1<=0 and hhi<=0 and v>0 and g>0:
        return a,g,v,4*g*v
    if L1>0 and L0>=0 and P<r and v>0:
        zL=z*(r-P)/L1
        fr=v-(H+2*X*c0*c1)/zL+min(g,0)/(zL**2)
        if fr>0:return a,fr,v,fr
    if L1<=0 and L0<0 and p>R and v>0:
        zL=z*(p-R)/(-L0)
        fr=v-(H+2*X*c0*c1)/zL+min(g,0)/(zL**2)
        if fr>0:return a,fr,v,fr
    if L1<=0 and L0<0 and P<r and v>0:
        zL=z*(r-P)/(-L0)
        fr=v-(H+2*X*c0*c1)/zL+min(g,0)/(zL**2)
        if fr>0:return a,fr,v,fr
    if L0>0 and g>0:
        zL=Z*max(abs(p-R),abs(P-r))/L0
        fr=g-(H+2*X*c0*c1)*zL+min(v,0)*zL**2
        if fr>0:return a,g,fr,fr
    return a,g,v,det
def rec(a,b,c,d,depth=0):
    for jj in ([None]+([f(v) for v in [ .225,.235,.245,.265,.28,.29,.30,.315,.215,.195,.155,.135,.18,.115,.205,.25,.4,.55]] if depth>=13 else [])):
        for chi in ([None,f(.16),f(.31),f(.06)] if b<=0 and c>1+H0*b/4 and uT+b-c*c<f(.13) else [None]):
            out=[mono(a,b,c,d,gam,jj,chi) for gam in [1/f(2.33)**2,f(3.00)**2]]
            if out[0][0]=='empty':return
            vals=tuple(min(x) for x in zip(*out))
            if len(vals)==4 and min(vals)>0:break
        if len(vals)==4 and min(vals)>0:break
    if vals[0]=='empty':return
    if len(vals)==4 and min(vals)>0:
        good.append((a,b,c,d,*vals))
        return
    assert depth < 24, tuple(map(float,(a,b,c,d,*vals)))
    if b-a>2*(d-c):
        rec(a,(a+b)/2,c,d,depth+1);rec((a+b)/2,b,c,d,depth+1)
    else:
        rec(a,b,c,(c+d)/2,depth+1);rec(a,b,(c+d)/2,d,depth+1)
for H0,H1,uT in [(f(1.1537),f(1.16),f(1.284)),(f(1.16),f(1.165),f(1.284)),(f(1.165),f(1.17),f(1.284)),(f(1.17),f(1.18),f(1.275)),(f(1.18),f(1.19),f(1.254)),(f(1.19),f(1.2),f(1.234)),(f(1.2),f(1.21),f(1.214)),(f(1.21),f(1.22),f(1.194)),(f(1.22),f(1.24),f(1.175)),(f(1.24),f(1.26),f(1.138)),(f(1.26),f(1.271),f(1.103))]:
  for a,b in [(-0.24,0),(0,0.29),(0.29,0.38),(0.38,.50)]:
    good=[];rec(f(a),f(b),f(1.015 if a>=0.29 else 0.83),f(1.15 if a>=0.38 else 1.336));print(len(good))
    if good: print([float(min(v[j] for v in good)) for j in range(4,8)])


from fractions import Fraction as Q
def f(x):return Q(str(x))
# Exact bivariate Bernstein check on the tail L >= 6/5, p <= 1.
# At (s,p) the cleared polynomial has degrees <=14,10.
from math import comb
def value(s,p):
    r=s+f(.288425);r1=s+f(.31775);m=f(4.015)-f(2.980)*s**2/r1**2
    d=1+s*(f(1.284)-p*p);rt=(d+C*C*s)/(2*C)
    t=f(.2295)*p+f(.0500)
    val=(f(8.990)-f(.271)/p)*(s*(1-p*p*s*s/r**2))**2 + p**4*((f(7.192)-f(.319)/p)-f(.68)*s*d) - f(.040)*p*p
    val-=f(1.913)*s*rt+(f(.145) if b<=f(.04) else f(.116))*p*d*s/t
    val-=(f(1.616)*p**4*d*s**7/r**6 + f(2.924)*p*p*m*s*rt+p**6*m*m*s*s)/f(4.6)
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
for a,b,C in [(0,f(.04),6),(f(.04),f(.125),f(3.3)),(f(.125),f(.20),f(2.8)),(f(.2),f(.45),2),(f(.45),Q(5,6),f(1.5))]:
 m=min(map(min,mm(mm(mat(10),[[value(a+(b-a)*Q(i,14),f(.264)+f(.736)*Q(j,10)) for j in range(11)] for i in range(15)]),mat(14))))
 print(m, float(m)); assert m>0 


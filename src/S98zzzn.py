from fractions import Fraction as Q
def f(x): return Q(str(x))
hh=Q(5,6)**4; bet=f(.215)
def mono(L0,L1,p0,p1,gam,jj=None,chi=None):
    if p0**2>uT+L1: return ('empty',)
    l,u=max(0,L0),max(0,L1); om,op=1-hh*u**4,1-hh*l**4
    r=1+min(H0*L0,H1*L0)/4; R=1+max(H0*L1,H1*L1)/4
    p,P=p0,min(p1,f(1.348))
    D=uT+L1-p*p
    j=f(.25) if p>=f(1.156) else f(.15)
    if L1<=0 and D<f(.10):j=f(.33)
    if L1<=0 and D<f(.04):j=f(.50)
    if L1>0 and P<f(1.05):j=f(.12)
    if p>f(1.24):j=f(.42)
    if jj is not None:j=jj
    xA=max(0,-L1);xB=max(0,-L0)
    fun=lambda x: x**2*(f(.48)-f(.215)*x**2+f(.076)*x**4)
    fun1=lambda x: x*(f(.96)-f(.86)*x**2+f(.456)*x**4)
    GA,GB=fun(xA),fun(xB)
    A0=f(.17)+f(.83)*(2*GA-GA**2)-j*P**4*D/r**6
    if A0<=0:return (A0,)
    c=H1**2/(4*A0)
    d=f(.01606)/(f(.24085)+f(.0484)/P-f(.01606)/j+f(.83)*((1-GB)*2*xA*fun1(xA)-f(3.06)*GB+f(.504)*GA**2-(L0<0)*(1-GA)*emax*(2*H1*fun1(xB)*max(0,1-p)+4*(f(.96)-f(2.58)*xA*xA+f(2.28)*xA**4)*D)))
    assert d>0
    E,F=2*(f(0.9)-1/r**2),2*(f(0.9)-1/R**2)
    a=f(1.15)+min(E*p**2,E*P**2)-c/H1**2*max(E**2,F**2)*P**4-d*f(0.9)**2*P**6/gam
    if a<=0 and (L1>0 or p<=R):return (a,)
    Z=(1+R/p)/(2*r*r); z=(1+r/P)/(2*R**2)
    T=2/p+2*P/r/(P+r); t=2/P+2*p/R/(p+R)
    X=D/(4*a) if a>0 else 0
    c0=max(abs((4*bet)*om*r**3-f(.225)*H1**2*(1+R+R**2)),abs((4*bet)*op*R**3-f(.225)*H0**2*(1+r+r**2)))
    c0hi=(4*bet)*op*R**3-f(.225)*H0**2*(1+r+r**2)
    bh=max(2/emax,2*H0**2/f(.25342)**2)+f(1.25)*H0**2-H1/p; bl=20-10*H0+(2*H1*(uT-1))/p
    def W(l): return l*l*(l*(bh*l-bl)-20*(uT-1))
    def Wp(l): return l*(4*bh*l*l-3*bl*l-40*(uT-1))
    W0=min(W(l),W(u),W(l)+(u-l)*Wp(l)/4,W(u)-(u-l)*Wp(u)/4,W(l)+(u-l)*Wp(l)/2+(u-l)**2*(12*bh*l*l-6*bl*l-40*(uT-1))/12)
    G=bet*p*om*H1*(1-H1/2)-f(.044)+bet*hh*min(p*p*W0,P*P*W0)
    y=f(.85)*(max(2/emax,2*H0**2/f(.25342)**2)-H1/p)-D*T*T*(c+d*P**2*gam+f(.85)*H1**2/4)
    H=max(abs(-(2*bet)*H1*P*op/z+(40*bet)*hh*p**3*r**2*l*l*l),abs(-(2*bet)*H0*p*om/Z+(40*bet)*hh*P**3*R**2*u*u*u))
    hhi=-(2*bet)*H0*p*om/Z+(40*bet)*hh*P**3*R**2*u*u*u
    Emin=(f(0.9)*H0)-(4*bet)*max(L1*om,L1*op)
    Emax=f(0.9)*H1-(4*bet)*min(L0*om,L0*op)
    U0=min(E*p**2,E*P**2)*H0/(2*A0) if E>=0 else E*P**2*H1/(2*A0)
    U1=max(F*p**2,F*P**2)*H1/(2*A0) if F>=0 else F*p**2*H0/(2*A0)
    tlo=f(.85)*H0-U1-2*d*f(.9)*P**4
    thi=f(.85)*H1-U0-2*d*f(.9)*p**4
    Z0=-(2*H1)/p-Emax*(P*P+P*R+R*R)/z+min(tlo*t,tlo*T)
    Z1=-(2*H0)/P-Emin*(p*p+p*r+r*r)/Z+max(thi*t,thi*T)
    c0lo=(4*bet)*om*r**3-f(.225)*H1**2*(1+R+R**2)
    hlo=-(2*bet)*H1*P*op/z+(40*bet)*hh*p**3*r**2*l*l*l
    if chi is not None and L1<=0 and p>R and D<f(.24):
        chi,beta0=chi
        if A0<=chi*D:return (-1,)
        ap=a+chi*p**2
        if ap<=0:return (ap,)
        G0=f(1.7592)-H1/(2*p)-beta0*D/(2*A0);G1=f(1.7592)-H0/(2*P)
        if G0<=0:return (-1,)
        zm=z*(p-R);zM=Z*(P-r)
        ex=D*(chi*G0**2-chi*A0*f(1.63)**2/(A0-chi*D)-beta0*(max(0,H1/(2*p)-f(.414))+beta0*D/(4*A0)))
        sg0=min(c0hi*L1,c0hi*L0)+min(Z0*zm,Z0*zM)-2*chi*P*G1-beta0*P
        sg1=max(c0lo*L1,c0lo*L0)+max(Z1*zm,Z1*zM)-2*chi*p*G0-beta0*p
        fp=min(G*L1**2,G*L0**2)+min(y*zm**2,y*zM**2)+min(0,hhi)*L1*zm-max(0,hhi)*(-L0)*zM+ex-D*max(-sg0,sg1)**2/(4*ap)
        return ap,fp,fp,fp
    if a<=0:return (a,)
    c1=max(abs(Z0),abs(Z1))
    v=y-X*c1**2;g=G-X*c0**2
    mix=[h-2*X*cc*dd for h in [hlo,hhi] for cc in [c0lo,c0hi] for dd in [Z0,Z1]]
    lm=min(mix);hm=max(mix)
    det=4*g*v-max(-lm,hm)**2
    if det>0 and g>0 and v>0:return a,g,v,det
    if L0>0 or L1<0:
        zz=[(pp-rr)*zz/ll for pp,rr in [(p,R),(P,r)] for ll in [L0,L1] for zz in [z,Z]]
        ze,zf=min(zz),max(zz)
        def mink(h):
            if v>0 and -2*v*zf<=h<=-2*v*ze:return g-h*h/(4*v)
            return g+min(ze*(h+ze*v),zf*(h+zf*v))
        fr=min(mink(lm),mink(hm))
        if fr>0:return a,fr,fr,fr
    return a,g,v,det
def rec(a,b,c,d,depth=0):
    for jj in ([None]+([f(v) for v in [ .14,.16,.135,.18,.115,.205,.25,.4,.55]] if depth>=13 else [])):
        for chi in ([None]+([(f(k),f(s0)) for k,s0 in [(0,.095),(0,.15),(.045,0),(.08,0),(.12,0),(.18,0),(.26,0),(.37,0),(.55,0)]] if depth>=9 and b<=0 and c>1+H0*b/4 else [])):
            out=[mono(a,b,c,d,gam,jj,chi) for gam in [1/f(2.41)**2,f(3.179)**2]]
            if out[0][0]=='empty':return
            vals=tuple(min(x) for x in zip(*out))
            if len(vals)==4 and min(vals)>0:break
        if len(vals)==4 and min(vals)>0:break
    if vals[0]=='empty':return
    if len(vals)==4 and min(vals)>0:
        good.append((a,b,c,d,*vals))
        return
    assert depth < 25, tuple(map(float,(H0,H1,a,b,c,d,*vals)))
    if b-a>2*(d-c):
        rec(a,(a+b)/2,c,d,depth+1);rec((a+b)/2,b,c,d,depth+1)
    else:
        rec(a,b,c,(c+d)/2,depth+1);rec(a,b,(c+d)/2,d,depth+1)

cuts=[f(t) for t in [1.168,1.175,1.182,1.19,1.195,1.2,1.21,1.22,1.23,1.24,1.25,1.27,1.29,1.311]]
for H0,H1 in zip(cuts,cuts[1:]):
 if H0>H1:continue
 d,emax,tmax=(28,f(.04612),f(1.31459)) if H0>=f(1.182) else (27,f(.04612),f(1.29960))
 emax=min(emax,f(.25342)**2/H0**2)
 uT=min(tmax,(d+H0)*f(.25342)**2/H0**2)
 for a,b in [(-.24,0),(0,.27),(.27,.29),(.29,.32),(.32,.47)]:
    good=[];rec(f(a),f(b),f(1.015 if a>=.29 else .83),f(1.15 if a>=.32 else 1.22 if a>=.27 else 1.348));print(len(good))
    if good: print([float(min(v[j] for v in good)) for j in range(4,8)])


from fractions import Fraction as Q
def f(x):return Q(str(x))
# Exact bivariate Bernstein check on the tail L >= 6/5, p <= 1.
# At (s,p) the cleared polynomial has degrees <=14,10.
from math import comb
def value(s,p):
    r=s+f(.292);r1=s+f(.32775);m=f(4.326)-f(3.226)*s**2/r1**2
    d=1+s*(f(1.315)-p*p);rt=(d+C*C*s)/(2*C)
    t=f(.2105)*p+f(.0484)
    ep=p1**2/f(1.3)**2
    val=((f(.425)/ep if sm else f(9.215))-f(.279)/p)*(s*(1-p*p*s*s/r**2))**2 + p**4*(((f(.430)/ep if sm else f(9.323))-f(.430)/p)-f(.86)*s*d) - f(.044)*p*p
    val-=f(2.137)*s*rt+(f(.163) if b<=f(.04) else f(.137))*p*d*s/t
    val-=(f(1.719)*p**4*d*s**7/r**6 + f(3.016)*p*p*m*s*rt+p**6*m*m*s*s)/f(4.6)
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
for sm,p0,p1 in [(True,f(.2513),f(.26)),(True,f(.26),f(.271)),(False,f(.271),1)]:
 for a,b,C in [(0,f(.04),6),(f(.04),f(.125),f(3.3)),(f(.125),f(.20),f(2.8)),(f(.2),f(.45),2),(f(.45),Q(5,6),f(1.5))]:
  m=min(map(min,mm(mm(mat(10),[[value(a+(b-a)*Q(i,14),p0+(p1-p0)*Q(j,10)) for j in range(11)] for i in range(15)]),mat(14))))
  print(m,float(m));assert m>0 

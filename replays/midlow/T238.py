from fractions import Fraction as Q
def f(x): return Q(str(x))
hh=Q(2,3)**3; bet=f(.16)
def mono(L0,L1,p0,p1,gam,jj=None):
    if p0**2>uT+L1: return ('empty',)
    l,u=max(0,L0),max(0,L1); om,op=1-hh*u**3,1-hh*l**3
    r=1+min(H0*L0,H1*L0)/4; R=1+max(H0*L1,H1*L1)/4
    p,P=p0,min(p1,f(1.348))
    D=uT+L1-p*p
    j=f(.25) if p>=f(1.156) else f(.15)
    if L1<=0 and D<f(.10):j=f(.33)
    if L1<=0 and D<f(.04):j=f(.50)
    if L1>0 and P<f(1.05):j=f(.12)
    if p>f(1.24):j=f(.42)
    if jj is not None:j=jj

    A0=f(.17)-j*P**4*D/r**6
    if A0<=0:return (A0,)
    c=H1**2/(4*A0)
    d=f(.02362)/(f(.40187)+f(.0744)/P-f(.02362)/j)
    assert d>0
    E,F=2*(f(0.9)-1/r**2),2*(f(0.9)-1/R**2)
    a=f(1.15)+min(E*p**2,E*P**2)-c/H1**2*max(E**2,F**2)*P**4-d*f(0.9)**2*P**6/gam
    if a<=0:return (a,)
    Z=(1+R/p)/(2*r*r); z=(1+r/P)/(2*R**2)
    T=2/p+2*P/r/(P+r); t=2/P+2*p/R/(p+R)
    X=D/(4*a) if a>0 else 0
    c0=max(abs((4*bet)*om*r**3-f(.225)*H1**2*(1+R+R**2)),abs((4*bet)*op*R**3-f(.225)*H0**2*(1+r+r**2)))
    c0hi=(4*bet)*op*R**3-f(.225)*H0**2*(1+r+r**2)
    bh=max(2/emax,2*H0**2/f(.30731)**2)+H0**2-H1/p; bl=16-8*H0+(2*H1*(uT-1))/p
    def W(l): return l*(l*(bh*l-bl)-16*(uT-1))
    def Wp(l): return (3*bh*l*l-2*bl*l-16*(uT-1))
    W0=min(W(l),W(u),W(l)+(u-l)*Wp(l)/3,W(u)-(u-l)*Wp(u)/3)
    G=bet*p*om*H1*(1-H1/2)-f(.018)+bet*hh*min(p*p*W0,P*P*W0)
    y=f(.85)*(max(2/emax,2*H0**2/f(.30731)**2)-H1/p)-D*T*T*(c+d*P**2*gam+f(.85)*H1**2/4)
    H=max(abs(-(2*bet)*H1*P*op/z+(32*bet)*hh*p**3*r**2*l*l),abs(-(2*bet)*H0*p*om/Z+(32*bet)*hh*P**3*R**2*u*u))
    hhi=-(2*bet)*H0*p*om/Z+(32*bet)*hh*P**3*R**2*u*u
    Emin=(f(0.9)*H0)-(4*bet)*max(L1*om,L1*op)
    Emax=f(0.9)*H1-(4*bet)*min(L0*om,L0*op)
    U0=min(E*p**2,E*P**2)*H0/(2*A0) if E>=0 else E*P**2*H1/(2*A0)
    U1=max(F*p**2,F*P**2)*H1/(2*A0) if F>=0 else F*p**2*H0/(2*A0)
    tlo=f(.85)*H0-U1-2*d*f(.9)*P**4
    thi=f(.85)*H1-U0-2*d*f(.9)*p**4
    Z0=-(2*H1)/p-Emax*(P*P+P*R+R*R)/z+min(tlo*t,tlo*T)
    Z1=-(2*H0)/P-Emin*(p*p+p*r+r*r)/Z+max(thi*t,thi*T)
    c0lo=(4*bet)*om*r**3-f(.225)*H1**2*(1+R+R**2)
    hlo=-(2*bet)*H1*P*op/z+(32*bet)*hh*p**3*r**2*l*l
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
        out=[mono(a,b,c,d,gam,jj) for gam in [1/f(2.34)**2,f(2.25)**2]]
        if out[0][0]=='empty':return
        vals=tuple(min(x) for x in zip(*out))
        if len(vals)==4 and min(vals)>0:break
    if len(vals)==4 and min(vals)>0:
        good.append((a,b,c,d,*vals))
        return
    assert depth < 25, tuple(map(float,(H0,H1,a,b,c,d,*vals)))
    if b-a>2*(d-c):
        rec(a,(a+b)/2,c,d,depth+1);rec((a+b)/2,b,c,d,depth+1)
    else:
        rec(a,b,c,(c+d)/2,depth+1);rec(a,b,(c+d)/2,d,depth+1)

cuts=[f(t) for t in [1.09,1.10,1.11,1.12,1.13,1.14,1.15]]
for H0,H1 in zip(cuts,cuts[1:]):
 emax=min(f(.09075),f(.30731)**2/H0**2)
 uT=f(1.125)
 for a,b in [(-.28,0),(0,.25),(.25,.45)]:
    good=[];rec(f(a),f(b),f(1.015 if a>=.25 else .92),f(1.15 if a>=.25 else 1.348));print(len(good))
    if good: print([float(min(v[j] for v in good)) for j in range(4,8)])
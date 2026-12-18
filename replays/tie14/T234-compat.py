from sympy.polys.fields import field
from sympy import QQ, Rational
Kxy,X,Y=field('X,Y',QQ)
def row(v):return [Kxy(QQ.convert(Rational(x))) for x in v.split()]
def check(f,name):
    u,v=f.numer,f.denom
    if v.get((0,0),0)<0:u,v=-u,-v
    def aff(w):
        L=w.get((1,0),0);R=w.get((0,1),0)
        for (i,j),a in w.items():
            if i+j<2 or a>=0:continue
            if i:L+=a
            else:R+=a
        return w.get((0,0),0)+min(L,0)+min(R,0)
    assert aff(v)>0
    z=aff(u)/v[(0,0)]
    print(name, u.degrees(), float(z))
    assert z>0
for args in [
 ".245218 .248 .959 .291 .491 1.11 .535 2.595 .20 3.6044 3.2801 3.2654 .35073 1.51085 .25965 .1117 .1029 -3.86898 4.985 .15643 1.05943 4.285 1.50336 1.20730 1.30896 11.884",
 ".248 .266 .948 .360 .4885 1.11 .580 2.615 .45 3.59968 3.26399 3.23792 .35752 1.58641 .26476 .14131 .1319 -3.88369 6.09443 .12023 1.07756 4.139 1.51414 1.20176 1.24265 14.187"]:
    a0,a1,m,nu,g,ep,ev,Cang,hc,z,be,j,p,c,A,s,u,al,t,rho,ga0,th,q,xi0,tau,eta=row(args)
    l,U,sg,w,T,bias,mu,sp,cut,vr=row(".26824 .2714 .671 .657 .967 .35 1.40 .110 7.7 3.161")
    a=a0+(a1-a0)*X;b=l+(U-l)*Y
    ga=ga0-3*(a-a0)-5*(b-l);xi=xi0*(a0/a)**2
    y=a/b; B=a*b; D=17*a*a+B-1; la=b*b; Z=w/b
    r=Cang/(20*A); h=b*hc/(20*A)
    zz=(h+b*nu)**2/(4*r)
    jj=2-(c*T**2-1)**2/mu
    K=1+c-r; ep0=r*(2-B)-c*b*ep
    J0=-c*b*bias+(1-r)*B+A*la*(4-2*tau)+T*h+zz
    J1=(1-r)*B*m*m+A*la*(5*jj-2*tau)+2*zz-c*b*ev-(2*r*B*T+2*h+b*nu)**2/(4*ep0)
    C=2*z*(1+t)+2*al+2*t*be+al**2
    ut=row(".00002")[0]/(20*A*a*a*la)
    k=(ut+c/(2*B)-A*tau*tau)/C
    aq=al**2+A*tau*tau/k
    zt=sg*t*q/(j/a+2*a/(j+B))
    ps=K*y*xi/(4*k*(B+j))
    xs=k*la/eta*(ps**2+33*ps*zt)
    gain=la*(K*y*xi/2-2*k*ps*B)-xs
    H=K*y*xi**2/(4*k)+4*z*(1+t)+6*al-B*(1+2*t)+aq*(4*rho+rho**2*(B-2))-2*sg*p*t/a+2*zt*j/a-eta*(B+2*j)
    V=-B*K*y*xi**2/(4*k)+aq-4*al*B-2*(1+t)*z*z-(2+4*t+2*eta)*a*a-aq*B*(2*rho+rho**2)+aq*rho**2*(1+D)+eta*(B+j)**2-J1/(k*la)+4*zt*a
    AA=ut+A+k*((2+4*t+2*eta)*a*a+2*sg*p*t*b+aq*(1-rho)**2*B-4*zt*a+vr/eta*(zt**2+ps*zt/33))
    LL=J0+k*la*((1+t)*z*z-2*B*(z*(1+t)+al)+aq*(D-B)+t*B*B-2*zt*j/b)
    EE=k*la*(t*(be+B)**2-2*zt*j/b)
    h2=la*g*Z*(1+u/y)**2-la*(y-g)*(Z-y)*u**2/(y*y*D)
    A2=1-la*(g+Z+2*u); E2=A2-2*la*(y-g)
    d2=la*g*Z*(1+u/y)**2*a*a
    R=g*(1+s)**2-(y-g)*s*s/D
    L2=(K+xs)*A2-LL-ga+gain
    E3=K*E2+xs*A2-EE-ga+gain
    D2=(K+xs)*h2-AA+ga*R
    p1=2*p*k*sg*t*(be+B+q)
    q1=k*sg*t*p*p+(K+xs)*d2
    e1=2*ga/b-2*k*zt*j+2*sg*K/b
    s1=-2*sg*K*g-k*sg*t*q*(2*be+q)-ga*(2*y*(1+s)+g)-2*k*zt*(2-j)*a
    f0=e1+th*(p1*th-q1*th*th+s1+sg*E3/la)
    f1=2*p1*th-3*q1*th**2+s1+sg*E3/la
    f2=p1-q1*(2*th+(1+sp)*cut)
    for n,v in [('eps',ep0),('k',k),('-H',-H),('-V',-V-B*H),('D2',D2),('L2',L2),('E3',E3),('f0c',f0-row('.04')[0]),('f1+',row('.13')[0]+f1),('f1-',row('.13')[0]-f1),('f2c',f2-row('.17')[0])]:
        check(v,n)
from sympy import Rational as r, symbols, binomial, Poly
s=symbols("s")
def row(xs):return [r(x) for x in xs.split()]
def bern(p,cuts):
    a=Poly(p,s)
    xs=[]
    for u,v in zip(cuts,cuts[1:]):
        A=Poly(a.as_expr().subs(s,u+(v-u)*s),s); d=A.degree()
        z=min(sum(A.nth(j)*binomial(k,j)/binomial(d,j) for j in range(k+1)) for k in range(d+1))
        xs.append(float(z))
        assert z>0
    print(a.degree(),xs)
l,U,v0,eY,bias=row('.26824 .2714 .2425 1.11 .35')
aum,T=row('.245 .967')
for inp in [".245218 .248 .959 .291 .491 .535 .20 .965", ".248 .266 .948 .36 .4885 .580 .45 .962"]:
    a0,a1,m,nu,g,eX,hh,tm=row(inp)
    q=1-U*a1;D=17*a1*a1+U*a1-1
    z=1-(2+U*a1+U**2*r('.373')*D)*g+l*l*(3*g*g-g)
    print("floor and center",float(z),float(q),float(D))
    assert z>0 and tm*tm<q and T*T>1-l*a0
    from math import isqrt
    def down(x):return r(isqrt(x.p*10**24//x.q),10**12)
    def up(x):return down(x)+r(1,10**12)
    ip,it=row(".373 .632")
    m0=down(q-U**2*D*(ip+(up(ip)+up(it/q))**2/2))
    jt=(2/r("1.66")+1/r("2.77"))*(r("3.26")*it+r(".205")*ip)
    n0=(a1+U*D*(it+U*up(ip*jt))/q)/m0
    print(float(m0),float(n0))
    assert m0>m and n0<nu
    dv=(a1+bias+v0*T)**2/(4*v0)-a0*m**3/(1-l*a0)
    print("delta",float(dv),float(T*dv+dv**2/(4*eY)))
    assert T*dv+dv**2/(4*eY)<eX
    A=r('1.17')*s*(1-r('.293')*s/U)
    h=r('2.2')-s
    bern(hh*(tm-s)**2*(s+tm)*4*h-s*s*A*((nu-v0)*4*h+A),row('0 .7 .82 .87 .89 .91 .927'))
M,m,e=r('.36'),r('.948'),r('2.2')
c=1-aum*(s+l)
H=(s-m)*(M*T**2+(s+T)*(s-aum-bias))
bern(H-2*eY*m*(s-T+m*c),row('1.8 3.82'))
G=eY*(s-T+m*c)**2-c*H
bern(G,row('1.8 2.2'))
bern(G-r('.575')*s*s*(s-e)/7,row('2.2 2.5 3.82'))
bern(eY*(s-r('1.14'))**2-r('.575')*s**3/7,row('2.2 4.4'))
print("small", float((M*T**2+(r('1.8')+T)*(r('1.8')-aum-bias))/(4*m)))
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
 ".24090 .244 .958 .294 .491 1.25 .006 2.648 3.07 3.17 3.118 .334 1.65 .2675 .15 .136 -3.85 4.7 .16 1.111 4.25 1.42 1.238 1.627 9.852",
 ".244 .259 .949 .354 .489 1.29 .013 2.664 3.05 3.15 3.054 .353 1.96 .2667 .19 .175 -3.91 4.5 .126 1.243 4 1.46 1.245 1.70 9.14"]:
    a0,a1,m,nu,g,ep,ev,Cang,z,be,j,p,c,A,s,u,al,t,rho,ga0,th,q,xi0,tau,eta=row(args)
    l,U,sg,w,T,hc,mu,sp,cut,vr=row(".26824 .2714 .671 .657 .968 .585 1.66 .110 7.7 3.161")
    a=a0+(a1-a0)*X;b=l+(U-l)*Y
    y=a/b; B=a*b; D=18*a*a+B-1; la=b*b; Z=w/b
    ga=ga0-3*(a-a0)-5*(b-l);xi=xi0*(a0/a)**2
    r=Cang/(20*A); h=b*hc/(20*A)
    zz=(h+b*nu)**2/(4*r)
    jj=2-(c*T**2-1)**2/mu
    K=1+c-r; ep0=r*(2-B)-c*b*ep
    J0=(1-r)*B+A*la*(4-2*tau)+T*h+zz
    J1=(1-r)*B*m*m+A*la*(5*jj-2*tau)+2*zz-c*b*ev-(2*r*B*T+2*h+b*nu)**2/(4*ep0)
    C=2*z*(1+t)+2*al+2*t*be+al**2
    k=(c/(2*B)-A*tau*tau)/C
    aq=al**2+A*tau*tau/k
    zt=sg*t*q/(j/a+2*a/(j+B))
    ps=K*y*xi/(4*k*(B+j))
    xs=k*la/eta*(ps**2+33*ps*zt)
    gain=la*(K*y*xi/2-2*k*ps*B)-xs
    H=K*y*xi**2/(4*k)+4*z*(1+t)+6*al-B*(1+2*t)+aq*(4*rho+rho**2*(B-2))-2*sg*p*t/a+2*zt*j/a-eta*(B+2*j)
    V=-B*K*y*xi**2/(4*k)+aq-4*al*B-2*(1+t)*z*z-(2+4*t+2*eta)*a*a-aq*B*(2*rho+rho**2)+aq*rho**2*(1+D)+eta*(B+j)**2-J1/(k*la)+4*zt*a
    AA=A+k*((2+4*t+2*eta)*a*a+2*sg*p*t*b+aq*(1-rho)**2*B-4*zt*a+vr/eta*(zt**2+ps*zt/33))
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
    for n,v in [('eps',ep0),('k',k),('-H',-H),('-V',-V),('D2',D2),('L2',L2),('E3',E3),('f0c',f0-row('.10')[0]),('f1+',row('.19')[0]+f1),('f1-',row('.19')[0]-f1),('f2c',f2-row('.30')[0])]:
        check(v,n)

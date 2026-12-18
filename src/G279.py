from sympy.polys.fields import field
from sympy import QQ
Kxy,X,Y=field('X,Y',QQ)
def row(v):return [Kxy(QQ(x)) for x in v.split()]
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
def run():
    l,U,sg,w,T,hc,mu,sp,cut,vr=row(".26824 .2689 .682 .657 .967 0 1.4 .110 7.7 3.161")
    a0,a1,m,nu,g,ep,ev,Cang=row(".2491 .249448 .962 .277 .491 1.22 .003 2.514")
    a=a1-(a1-a0)*X;b=l+(U-l)*Y
    y=a/b; B=a*b; D=16*a*a+B-1; la=b*b; Z=w/b
    z,be,j,p,c,A,s,u,al,t,rho,ga,th,q,xi,tau,eta,o,ww=row(".54118 3.73553 2.75087 .072114 .38647 .249424 .074296 .068716 -3.01903 28.6504 .02719 .008795 4.55972 .41084 1.04881 .93613 10.78988 .47141 .41163")
    F,G,hs,d0,lm,ln,zeta,eps,cr,lc=row(".0928 .1677 .117 .13645 .280 .26 .017 .00004 .96124 .373")
    r=Cang/(20*A); price=eps/(20*A*a*a*la)
    N=1-o*(1-lm);n=1-o*(1-ln)
    scale=b*F/(1-B)/o
    h=b*hc/(20*A)+la*hs/scale
    zz=(h+b*nu*N)**2/(4*r)
    jj=2*N**2-(2*n-1-c*T*T)**2/mu
    dg=la*zeta/scale
    K=1+c-r-o+dg*(2*ww-row('1.703')[0]*b*ww**2)
    ep0=r*(2-B)-c*b*ep
    J0=(1-o*(2-lm)-r)*B+A*la*(5*N*N-1-2*tau)+T*h+zz+la*G/scale-la*dg*ww**2
    J1=(1-r)*B*m*m+A*la*(5*jj-2*tau)+2*zz-c*b*ev-(2*r*B*T+2*h+b*nu*(2*N-1))**2/(4*ep0)
    C=2*z*(1+t)+2*al+2*t*be+al**2
    k=(c/(2*B)+price-A*tau*tau)/C
    aq=al**2+A*tau*tau/k
    zt=sg*t*q/(j/a+2*a/(j+B))
    ps=K*y*xi/(4*k*(B+j))
    xs=k*la/eta*(ps**2+33*ps*zt)
    gain=la*(K*y*xi/2-2*k*ps*B)-xs
    H=K*y*xi**2/(4*k)+4*z*(1+t)+6*al-B*(1+2*t)+aq*(4*rho+rho**2*(B-2))-2*sg*p*t/a+2*zt*j/a-eta*(B+2*j)
    V=-B*K*y*xi**2/(4*k)+aq-4*al*B-2*(1+t)*z*z-(2+4*t+2*eta)*a*a-aq*B*(2*rho+rho**2)+aq*rho**2*(1+D)+eta*(B+j)**2-J1/(k*la)+4*zt*a
    AA=A+price+dg*ww**2+k*((2+4*t+2*eta)*a*a+2*sg*p*t*b+aq*(1-rho)**2*B-4*zt*a+vr/eta*(zt**2+ps*zt/33))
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

    gap=D*D2+d0*(cr*b-a)/scale
    for n,v in [('eps',ep0),('k',k),('-H',-H),('-V',-V-H*B),('gap0',gap),('gap1',gap+D*lc*L2),('E3',E3),('f0c',f0-row('.015')[0]),('f1+',row('.056')[0]+f1),('f1-',row('.056')[0]-f1),('f2c',f2-row('.058')[0])]:
        check(v,n)
run()
from sympy.polys.fields import field
from sympy import QQ
Kxy,X,Y=field('X,Y',QQ)
def row(v):return [Kxy(QQ(x)) for x in v.split()]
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
def run():
    l,U,sg,w,T,hc,mu,sp,cut,vr=row(".2689 .2714 .682 .657 .967 .115 1.4 .110 7.7 3.161")
    a0,a1,m,nu,g,ep,ev,Cang=row(".248 .249448 .962 .277 .491 1.22 .003 2.591")
    a=a1-(a1-a0)*X;b=l+(U-l)*Y
    y=a/b; B=a*b; D=16*a*a+B-1; la=b*b; Z=w/b
    z,be,j,p,c,A,s,u,al,t,rho,ga,th,q,xi,tau,eta,o,ww=row(".6255 3.70475 2.6018 .0716 .4088 .25525 .0685 .065 -3.0542 32 -.06326 .001 4.439 .41058 1.0525 .9685 12.8058 .484 .418")
    F,G,hs,d0,lm,ln,zeta,eps,cr,lc=row(".0937 .1688 .117 .1353 .294 .16 .017 .00002 .96124 .373")
    r=Cang/(20*A); price=eps/(20*A*a*a*la)
    N=1-o*(1-lm);n=1-o*(1-ln)
    scale=b*F/(1-B)/o
    h=b*hc/(20*A)+la*hs/scale
    zz=(h+b*nu*N)**2/(4*r)
    jj=2*N**2-(2*n-1-c*T*T)**2/mu
    dg=la*zeta/scale
    K=1+c-r-o+dg*(2*ww-row('1.703')[0]*b*ww**2)
    ep0=r*(2-B)-c*b*ep
    J0=(1-o*(2-lm)-r)*B+A*la*(5*N*N-1-2*tau)+T*h+zz+la*G/scale-la*dg*ww**2
    J1=(1-r)*B*m*m+A*la*(5*jj-2*tau)+2*zz-c*b*ev-(2*r*B*T+2*h+b*nu*(2*N-1))**2/(4*ep0)
    C=2*z*(1+t)+2*al+2*t*be+al**2
    k=(c/(2*B)+price-A*tau*tau)/C
    aq=al**2+A*tau*tau/k
    zt=sg*t*q/(j/a+2*a/(j+B))
    ps=K*y*xi/(4*k*(B+j))
    xs=k*la/eta*(ps**2+33*ps*zt)
    gain=la*(K*y*xi/2-2*k*ps*B)-xs
    H=K*y*xi**2/(4*k)+4*z*(1+t)+6*al-B*(1+2*t)+aq*(4*rho+rho**2*(B-2))-2*sg*p*t/a+2*zt*j/a-eta*(B+2*j)
    V=-B*K*y*xi**2/(4*k)+aq-4*al*B-2*(1+t)*z*z-(2+4*t+2*eta)*a*a-aq*B*(2*rho+rho**2)+aq*rho**2*(1+D)+eta*(B+j)**2-J1/(k*la)+4*zt*a
    AA=A+price+dg*ww**2+k*((2+4*t+2*eta)*a*a+2*sg*p*t*b+aq*(1-rho)**2*B-4*zt*a+vr/eta*(zt**2+ps*zt/33))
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

    gap=D*D2+d0*(cr*b-a)/scale
    for n,v in [('eps',ep0),('k',k),('-H',-H),('-V',-V-H*B),('gap0',gap),('gap1',gap+D*lc*L2),('E3',E3),('f0c',f0-row('.0144')[0]),('f1+',row('.058')[0]+f1),('f1-',row('.058')[0]-f1),('f2c',f2-row('.061')[0])]:
        check(v,n)
run()

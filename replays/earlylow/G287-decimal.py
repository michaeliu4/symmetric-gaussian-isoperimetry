from sympy.polys.fields import field
from sympy import QQ, Rational
def Qexact(*args): return QQ.convert(Rational(*args))
Kxy,X,Y=field('X,Y',QQ)
def row(v):return [Kxy(Qexact(x)) for x in v.split()]
def check(f,name):
    u,v=f.numer,f.denom
    if v.get((0,0),0)<0:u,v=-u,-v
    from math import comb
    def aff(w):
        n,m=w.degrees()
        A=[[sum(w.get((k,j),0)*Qexact(comb(i,k),comb(n,k)) for k in range(i+1)) for j in range(m+1)] for i in range(n+1)]
        return min(sum(A[i][k]*Qexact(comb(j,k),comb(m,k)) for k in range(j+1)) for i in range(n+1) for j in range(m+1))
    assert aff(v)>0
    z=aff(u)/v[(0,0)]
    print(name, u.degrees(), float(z))
    assert z>0
    
for d,args in enumerate([".33492 .34098 .291 .29215 .935 .951 .37 .485 .94123 .458 .08168 .158 .13016 .3461 1.452863 3.399059 2.517639 .208716 .541974 .264237 .176981 .150719 -3.011141 22.142484 -.173398 .112789 4.290772 .829109 1.144652 1.117995 19.955497 .387334 .409662 .594",".31766 .32285 .280 .2807 .942 .955 .35 .485 .94672 .426 .08433 .1603 .1316 .3281 .73331 3.481426 2.520559 .095048 .449906 .263234 .157792 .135045 -2.671239 25.763759 -.1424 .007589 5.491363 .458082 1.111514 .944447 11.045277 .44888 .410328 .561"],12):
    l,U,a0,a1,m,P,nu,g,cr,ell,F,GG,d0,Lm,z,be,j,p,c,A,s,u,al,t,rho,ga,th,q,xi0,tau,eta,o,psi,w=row(args)
    epY,epX,sg,sp,cut,vr,bias,mu,hs,om,Cang,hc=row("1.08 .5 .684 .11 6.55 3.44 .35 1.38 .113 6.82 3.78 .031")
    a=a1-(a1-a0)*X;b=l+(U-l)*Y
    D=d*a*a+b*a-1;B=b*a;y=a/b;la=b*b
    Z=w/b
    xi=xi0*(a0/a)**2
    scale=b*F/(o*(1-B))
    N=1-o*(1-Lm)
    r=Cang/(4*om*A)
    hh=b*hc/(4*om*A)+la*hs/scale
    zz=(hh+b*nu*N)**2/(4*r)
    jj=2*N**2-max((c*P**2-(1-2*o))**2,(2*N-1-c*m*m)**2)/mu
    dg=la*Qexact('.016')/scale
    K=1+c-r-o+dg*(2*psi-Qexact('1.703')*b*psi**2)
    eps0=r*(2-B)-c*b*epY
    J0=-c*bias*b+(1-o*(2-Lm)-r)*B+A*la*(om*N*N-1-2*tau)+P*hh+zz+la*GG/scale-la*dg*psi**2
    J1=(1-r)*B*m*m+A*la*(om*jj-2*tau)+2*zz-c*b*epX-(2*r*B*P+2*hh+b*nu*(2*N-1))**2/(4*eps0)
    C=2*z*(1+t)+2*al+2*t*be+al**2
    k=(c/(2*B)+0-A*tau*tau)/C
    aq=al**2+A*tau*tau/k
    zt=sg*t*q/(j/a+2*a/(j+B))
    ps=K*y*xi/(4*k*(B+j))
    xs=k*la/eta*(ps**2+33*ps*zt)
    gain=la*(K*y*xi/2-2*k*ps*B)-xs
    H=K*y*xi**2/(4*k)+4*z*(1+t)+6*al-B*(1+2*t)+aq*(4*rho+rho**2*(B-2))-2*sg*p*t/a+2*zt*j/a-eta*(B+2*j)
    V=-B*K*y*xi**2/(4*k)+aq-4*al*B-2*(1+t)*z*z-(2+4*t+2*eta)*a*a-aq*B*(2*rho+rho**2)+aq*rho**2*(1+D)+eta*(B+j)**2-J1/(k*la)+4*zt*a
    AA=A+dg*psi**2+k*((2+4*t+2*eta)*a*a+2*sg*p*t*b+aq*(1-rho)**2*B-4*zt*a+vr/eta*(zt**2+ps*zt/33))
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
    for n,v in [('eps',eps0),('k',k),('-H',-H),('-V',-V-B*H),('gap',gap),('gapL',gap+D*ell*L2),('E3',E3),('f0',f0),('f2',f2),('gram',4*f0*f2-f1*f1)]:
        check(v,n)

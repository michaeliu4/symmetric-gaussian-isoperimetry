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
    
data=[
  "9 0.29215 0.296 0.594 0.458 0.88 0.932 0.388 0.95 0.4859 0.474 3.168 3.583168 3.018287 3.059782 0.58841 1.392437 0.261528 0.17604 0.155771 -3.753693 6.758927 0.198757 0.935695 4.0 1.976387 1.321595 1.516883 18.510378 0.0 26.780414 3.0 4.522291",
  "9 0.296 0.302 0.65 0.477 0.88 0.925 0.42 0.95 0.4846 0.487 3.302 3.584357 2.998577 3.035388 0.577489 1.618196 0.270462 0.216838 0.194254 -3.702886 7.941786 0.143147 0.959497 4.0 1.902347 1.286765 1.501652 20.742436 0.0 26.95459 3.0 4.94273",
  "9 0.302 0.33289 0.68 0.509 0.96 0.89 0.601 0.949 0.4781 0.57 3.377 3.647426 3.015195 3.078788 0.62058 1.439804 0.272976 0.290521 0.259579 -3.636128 18.606892 0.126351 0.816896 4.0 1.9705 1.300506 1.310701 48.176132 0.0 29.448232 2.710438 4.192937",
  "10 0.2807 0.284 0.561 0.426 0.88 0.9405 0.359 0.955 0.4874 0.476 3.088 3.428909 3.083189 3.068599 0.551561 1.383893 0.262239 0.15825 0.14274 -3.745533 3.415799 0.18217 1.01389 4.0 1.922902 1.281625 1.495552 8.849217 0.0 28.816263 2.999954 3.511632",
  "10 0.284 0.29 0.62 0.441 0.9 0.935 0.387 0.954 0.4863 0.487 3.225 3.432454 3.075581 3.043794 0.536524 1.656349 0.27058 0.193289 0.176719 -3.833498 3.679881 0.138968 1.074264 4.0 1.839811 1.247844 1.464129 8.952336 0.0 28.918246 3.0 4.94273",
  "10 0.29 0.31588 0.65 0.459 0.96 0.91 0.52 0.953 0.4815 0.55 3.298 3.564343 3.015909 3.08864 0.526788 1.657392 0.273501 0.253757 0.238686 -3.946174 7.556087 0.085483 0.994055 4.0 1.747257 1.265218 1.386498 18.178083 0.0 28.11653 2.987139 4.940141"
]
for i,args in enumerate(data):
    print("row",i+1)
    tie,a0,a1,w,ell,ep,m,nu,T,g,ev,vr,z,be,j,p,c,A,s,u,al,t,rho,ga0,th,q,xi0,tau,eta,dummy,bal,ga1,ga2=row(args)
    l,U=row(".33492 .34098" if tie==9 else ".31766 .32285")
    bias,sg=row(".33 .684")
    Cang,hc,mu,o,err=row("2.84 .15 1.38 5.4 .00004" if i%3==0 else "2.66 .54 1.58 4.9 0")
    a=a0+(a1-a0)*X;b=l+(U-l)*Y
    ga=ga0-ga1*(a-a0)-ga2*(b-l);xi=xi0*(a0/a)**2
    D=(tie+3)*a*a+a*b-1;dlo=D
    y=a/b; B=a*b;  la=b*b; Z=w/b
    r=Cang/(4*o*A); h=b*hc/(4*o*A)
    zz=(h+b*nu)**2/(4*r)
    jj=2-(c*T**2-1)**2/mu
    K=1+c-r; ep0=r*(2-B)-c*b*ep
    J0=-c*b*bias+(1-r)*B+A*la*(o-1-2*tau)+T*h+zz
    J1=(1-r)*B*m*m+A*la*(o*jj-2*tau)+2*zz-c*b*ev-(2*r*B*T+2*h+b*nu)**2/(4*ep0)
    C=2*z*(1+t)+2*al+2*t*be+al**2
    ut=err/(4*o*A*a*a*la)
    k=(ut+c/(2*B)-A*tau*tau)/C
    aq=al**2+A*tau*tau/k
    zt=sg*t*q/(j/a+2*a/(j+B))
    ps=K*y*xi/(4*k*(B+j))
    xs=k*la/eta*(ps**2+bal*ps*zt)
    gain=la*(K*y*xi/2-2*k*ps*B)-xs
    H=K*y*xi**2/(4*k)+4*z*(1+t)+6*al-B*(1+2*t)+aq*(4*rho+rho**2*(B-2))-2*sg*p*t/a+2*zt*j/a-eta*(B+2*j)
    V=-B*K*y*xi**2/(4*k)+aq-4*al*B-2*(1+t)*z*z-(2+4*t+2*eta)*a*a-aq*B*(2*rho+rho**2)+aq*rho**2*(1+D)+eta*(B+j)**2-J1/(k*la)+4*zt*a
    AA=ut+A+k*((2+4*t+2*eta)*a*a+2*sg*p*t*b+aq*(1-rho)**2*B-4*zt*a+vr/eta*(zt**2+ps*zt/bal))
    LL=J0+k*la*((1+t)*z*z-2*B*(z*(1+t)+al)+aq*(D-B)+t*B*B-2*zt*j/b)
    EE=k*la*(t*(be+B)**2-2*zt*j/b)
    A2=1-la*(g+Z+2*u); E2=A2-2*la*(y-g)
    d2=la*g*Z*(1+u/y)**2*a*a
    L2=(K+xs)*A2-LL-ga+gain
    E3=K*E2+xs*A2-EE-ga+gain
    def D2at(d):return (K+xs)*(la*g*Z*(1+u/y)**2-la*(y-g)*(Z-y)*u**2/(y*y*d))-AA+ga*(g*(1+s)**2-(y-g)*s*s/d)
    D2=D2at(dlo)
    p1=2*p*k*sg*t*(be+B+q)
    q1=k*sg*t*p*p+(K+xs)*d2
    e1=2*ga/b-2*k*zt*j+2*sg*K/b
    s1=-2*sg*K*g-k*sg*t*q*(2*be+q)-ga*(2*y*(1+s)+g)-2*k*zt*(2-j)*a

    th=1/(b*g); sp=w*w/(4-la)
    f0=E3+la/sg*(p1*th-q1*th*th+e1/th+s1)
    gr=4*(1+sp)*q1*e1/th-(p1-(1-sp)*q1*th)**2
    for n,v in [('eps',ep0),('k',k),('-H',-H),('-V',-V-B*H),('D2+ellL2',D2+ell*L2),('D2',D2),('E3',E3),('f0',f0),('gram',gr)]:
        check(v,n)

from math import isqrt,comb
def down(x): return Qexact(isqrt(int(x.numerator)*10**24//int(x.denominator)),10**12)
def up(x): return down(x)+Qexact(1,10**12)
r=Qexact
def ri(xs):return [r(x) for x in xs.split()]
for i,args in enumerate(data):
    k,a0,a1,w,e,ep,m,nu,T,g,ev,vr,z,be,j,p0,c,A,*rest=ri(args)
    l,U,j0,v0=ri(".33492 .34098 .323 .28867" if k==9 else ".31766 .32285 .285 .27735")
    d=k+3; D=d*a1*a1+a1*U-1; L=e*D; Tmax=r(".570")*D+j0*L; q=1-U*a1
    assert d*a0*a0+a0*l>1 and 1-a0*l<T*T and c*m*m>1
    z=1-(2+U*a1+U*U*L)*g+l*l*(3*g*g-g)
    m0=down(q-U*U*(L+(up(L)+up(Tmax/q))**2/2))
    n0=(a1+U*(Tmax+U*up(r("4.60")*L*Tmax))/q)/m0
    vN=w*w/(1+w*w-U*w)
    s0=1-(1-l/w)*vN; v1=(r("1.031")+s0)**2/(4*r("1.031")*s0);v2=up(vN/s0)
    av=1-U*U/8; xx=(v2+up(v2*v2+8*v1*av))/(2*av)
    dg=(a1+r(".33")+v0*T)**2/(4*v0)-m*m*max(v0,a0*m/(1-l*a0))
    ex=T*dg+dg*dg/(4*ep)
    sm=(nu*T*T+(r("1.5")+T)*(r("1.5")-a0-r(".33")))/(4*m)
    print("inputs",i+1,*map(float,[z,m0,n0,xx*xx+r(".24")**2,ex,sm]))
    assert z>0 and d*v0*v0<1 and m0>m and nu>n0 and 2*a1/(j+l*a0)<r(".24") and xx*xx+r(".24")**2<vr and ev>ex and ep>sm
    if i%3:
        for j in range(4):
            s=r("1.5")+(1/a0-l-r("1.5"))*(j+X)/4
            assert T*(1-a0*(r("1.5")+l))<r("1.5")-T
            cs=1-a0*(s+l)
            M=(s-m)*(nu*m*m+(s+m)*(s-a0-r(".33")))
            check(ep*(s-(1-cs)*T)**2-cs*M,"quartic")

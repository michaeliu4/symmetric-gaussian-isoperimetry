from sympy.polys.fields import field
from sympy import QQ
Kxy,X,Y=field('X,Y',QQ)
from fractions import Fraction
def row(v):
 qs=[Fraction(x) for x in v.split()]
 return [Kxy(QQ(q.numerator,q.denominator)) for q in qs]
def check(f,name):
    u,v=f.numer,f.denom
    if v.get((0,0),0)<0:u,v=-u,-v
    from math import comb
    def aff(w):
        n,m=w.degrees()
        A=[[sum(w.get((k,j),0)*QQ(comb(i,k),comb(n,k)) for k in range(i+1)) for j in range(m+1)] for i in range(n+1)]
        return min(sum(A[i][k]*QQ(comb(j,k),comb(m,k)) for k in range(j+1)) for i in range(n+1) for j in range(m+1))
    assert aff(v)>0
    z=aff(u)/v[(0,0)]
    print(name, u.degrees(), float(z))
    assert z>0
    
for args in [".251 .2519 .958 .2905 .4907 1.11 .51 2.530 .145 .26 3.445771 3.30569 3.164462 .331334 1.3675 .257004 .100729 .091697 -3.781664 9.532597 .103879 .891558 4.520734 1.407653 1.172087 1.336853 21.7655",".2519 .255 .956 .302 .4903 1.11 .52 2.546 .18 0 3.694402 3.241944 3.245316 .363317 1.415744 .257487 .111644 .101813 -3.893152 7.870972 .180038 .961538 4.026983 1.521672 1.231931 1.353601 19.773074",".255 .269 .946 .359 .4883 1.11 .55 2.628 .35 0 3.662506 3.221417 3.233362 .374325 1.547916 .264881 .142834 .131866 -3.833708 8.205836 .13652 1.007523 3.860313 1.543423 1.223668 1.305839 19.908578"]:
    a0,a1,m,nu,g,ep,ev,Cang,hc,ell,z,be,j,p,c,A,s,u,al,t,rho,ga0,th,q,xi0,tau,eta=row(args)
    l,U,sg,w,T,bias,mu,sp,cut,vr=row(".27842 .28194 .682 .702 .965 .35 1.379 .126 7.40 3.25")
    a=a0+(a1-a0)*X;b=l+(U-l)*Y
    ga=ga0-3*(a-a0)-5*(b-l);xi=xi0*(a0/a)**2
    y=a/b; B=a*b; D=16*a*a+B-1; la=b*b; Z=w/b
    r=Cang/(row("19.92")[0]*A); h=b*hc/(row("19.92")[0]*A)
    zz=(h+b*nu)**2/(4*r)
    jj=2-(c*T**2-1)**2/mu
    K=1+c-r; ep0=r*(2-B)-c*b*ep
    J0=-c*b*bias+(1-r)*B+A*la*(row("3.98")[0]-2*tau)+T*h+zz
    J1=(1-r)*B*m*m+A*la*(row("4.98")[0]*jj-2*tau)+2*zz-c*b*ev-(2*r*B*T+2*h+b*nu)**2/(4*ep0)
    C=2*z*(1+t)+2*al+2*t*be+al**2
    ut=row(".00004")[0]/(row("19.92")[0]*A*a*a*la)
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
    for n,v in [('eps',ep0),('k',k),('-H',-H),('-V',-V-B*H),('D2+ellL2',D2+ell*L2),('L2',L2),('E3',E3),('f0',f0),('f2',f2),('gram',4*f0*f2-f1*f1)]:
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
l,U,v0,eY,bias=row('.27842 .28194 .25 1.11 .35')
aum,T=row('.251 .965')
for inp in [".251 .2519 .958 .2905 .4907 .510 .145 .9638", ".2519 .255 .956 .302 .4903 .520 .18 .9633", ".255 .269 .946 .359 .4883 .550 .35 .9613"]:
    a0,a1,m,nu,g,eX,hh,tm=row(inp)
    q=1-U*a1;D=16*a1*a1+U*a1-1
    z=1-(2+U*a1+U**2*r('.398')*D)*g+l*l*(3*g*g-g)
    print("floor and center",float(z),float(q),float(D))
    assert z>0 and tm*tm<q and T*T>1-l*a0
    from math import isqrt
    def down(x):return r(isqrt(x.p*10**24//x.q),10**12)
    def up(x):return down(x)+r(1,10**12)
    ip,it=row(".398 .645")
    m0=down(q-U**2*D*(ip+(up(ip)+up(it/q))**2/2))
    jt=(2/r("1.65")+1/r("2.73"))*(r("3.26")*it+r(".19")*ip)
    n0=(a1+U*D*(it+U*up(ip*jt))/q)/m0
    print(float(m0),float(n0))
    assert m0>m and n0<nu
    dv=(a1+bias+v0*T)**2/(4*v0)-a0*m**3/(1-l*a0)
    print("delta",float(dv),float(T*dv+dv**2/(4*eY)))
    assert T*dv+dv**2/(4*eY)<eX
    A=r('1.311')*s*(1-r('.308')*s/U)
    h=r('2.2')-s
    bern(hh*(tm-s)**2*(s+tm)*4*h-s*s*A*((nu-v0)*4*h+A),row('0 .7 .82 .87 .89 .91 .916'))
M,m,e=r('.36'),r('.946'),r('2.2')
c=1-aum*(s+l)
H=(s-m)*(M*T**2+(s+T)*(s-aum-bias))
bern(H-2*eY*m*(s-T+m*c),row('1.8 3.82'))
G=eY*(s-T+m*c)**2-c*H
bern(G,row('1.8 2.2'))
bern(G-r('.563')*s*s*(s-e)/7,row('2.2 2.5 3.82'))
bern(eY*(s-r('1.14'))**2-r('.563')*s**3/7,row('2.2 4.4'))
print("small", float((M*T**2+(r('1.8')+T)*(r('1.8')-aum-bias))/(4*m)))
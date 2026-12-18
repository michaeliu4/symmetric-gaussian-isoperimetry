from sympy.polys.fields import field
from sympy import QQ
from fractions import Fraction
def exact_QQ(x):
    f=Fraction(x)
    return QQ(f.numerator,f.denominator)
Kxy,X,Y=field('X,Y',QQ)
def row(v):return [Kxy(exact_QQ(x)) for x in v.split()]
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
    
data=[
 "12 0.2642 0.267 0.949 0.335 0.4891 1.024 0.518 0.69325 0.961 0.146 0.125 0 0 7.06 0.550863 5.844293 3.734255 3.168176 3.192633 0.377212 1.839895 0.268026 0.163494 0.150305 -3.847808 15.113976 0.105715 1.039382 3.889031 1.511285 1.213208 1.430972 37.461876",
 "12 0.2667 0.2781 0.941 0.384 0.4875 1.024 0.545 0.69325 0.961 0.24 0.146 0 0 7.08 3.932911 7.179359 3.789109 3.150598 3.184035 0.379078 1.902829 0.269906 0.189843 0.176373 -3.922447 48.089943 0.051944 1.03213 3.930363 1.513532 1.211277 1.344418 120",
 "11 0.2727 0.2755 0.944 0.352 0.4882 1.024 0.513 0.694 0.958 0.146 0.125 0 0 6.77 0.759793 5.473749 3.706415 3.119626 3.155259 0.422166 1.693503 0.26828 0.167622 0.152244 -3.781541 14.850372 0.127259 0.945194 3.960483 1.617465 1.23445 1.434944 37.585228",
 "11 0.2753 0.287 0.935 0.407 0.4863 1.024 0.541 0.694 0.958 0.24 0.146 0 0 6.8 4.312831 6.277303 3.761531 3.102292 3.14646 0.424458 1.733056 0.270567 0.194471 0.178527 -3.821194 47.081856 0.093898 0.931565 3.708748 1.620448 1.23229 1.37305 119.999952"
]
for args in data:
    tie,a0,a1,m,nu,g,ep,ev,sg,T,D,dlo,ell,dm,cut,ga1,ga2,z,be,j,p,c,A,s,u,al,t,rho,ga0,th,q,xi0,tau,eta=row(args)
    l,U,w=row(".28985 .29381 .75" if tie==12 else ".30281 .30731 .78")
    bias,mu,sp,vr=row(".35 1.62 .156 3.71")
    Cang,hc=row(".585 .585")
    Cang=row("2.5682")[0]+row(".27")[0]*nu
    a=a0+(a1-a0)*X;b=l+(U-l)*Y
    ga=ga0-ga1*(a-a0)-ga2*(b-l);xi=xi0*(a0/a)**2
    D=(tie+3)*a*a+a*b-1;dlo=D
    y=a/b; B=a*b;  la=b*b; Z=w/b
    r=Cang/(row("19.72")[0]*A); h=b*hc/(row("19.72")[0]*A)
    zz=(h+b*nu)**2/(4*r)
    jj=2-(c*T**2-1)**2/mu
    K=1+c-r; ep0=r*(2-B)-c*b*ep
    J0=-c*b*bias+(1-r)*B+A*la*(row("3.93")[0]-2*tau)+T*h+zz
    J1=(1-r)*B*m*m+A*la*(row("4.93")[0]*jj-2*tau)+2*zz-c*b*ev-(2*r*B*T+2*h+b*nu)**2/(4*ep0)
    C=2*z*(1+t)+2*al+2*t*be+al**2
    ut=0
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
    A2=1-la*(g+Z+2*u); E2=A2-2*la*(y-g)
    d2=la*g*Z*(1+u/y)**2*a*a
    L2=(K+xs)*A2-LL-ga+gain
    E3=K*E2+xs*A2-EE-ga+gain
    def D2at(d):return (K+xs)*(la*g*Z*(1+u/y)**2-la*(y-g)*(Z-y)*u**2/(y*y*d))-AA+ga*(g*(1+s)**2-(y-g)*s*s/d)
    D2=D2at(dlo)
    if ell: check(D2at(dm),"D2mid")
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

from math import isqrt
def down(x):return r(isqrt(x.p*10**24//x.q),10**12)
def up(x):return down(x)+r(1,10**12)
for inp in data:
 tie,a0,a1,m,nu,g,ep,ev,sg,T,D,dlo,ell,dm,cut,ga1,ga2,z,be,j,p,c,*_=row(inp)
 l,U,w,ip,it=row(".28985 .29381 .75 .394 .716" if tie==12 else ".30281 .30731 .78 .426 .746")
 bias=r(".35")
 d,v0=row("15 .2581" if tie==12 else "14 .2672")
 assert d*a0*a0+a0*U<1+dlo and d*a1*a1+a1*l>1+D
 assert 1/(g*l)<cut and c*m*m>1 and 2*a1/(l*a0+j)<r(".22")
 q=1-U*a1
 assert v0**2*d<1 and T*T>1-l*a0
 z=1-(2+U*a1+U**2*ip*D)*g+l*l*(3*g*g-g)
 assert z>0

 m0=down(q-U**2*D*(ip+(up(ip)+up(it/q))**2/2))
 jt=(2/r("1.62")+1/r("2.66"))*(r("3.26")*it+r(".235")*ip)
 n0=(a1+U*D*(it+U*up(ip*jt))/q)/m0
 print('floor and center',*[float(val) for val in [z,m0,n0]])
 assert m0>m and n0<nu
 dv=(a1+bias+v0*T)**2/(4*v0)-a0*m**3/(1-l*a0)
 print("delta",float(dv),float(T*dv+dv**2/(4*ep)))
 assert T*dv+dv**2/(4*ep)<ev
 small=(T*T*nu+(r('1.8')+T)*(r('1.8')-a0-bias))/(4*m)
 print('small',float(small)); assert small<ep
 c=1-a0*(s+l)
 M=(s-m)*(nu*m*m+(s+m)*(s-a0-bias))
 assert 1/a0-l<r("4.27")
 bern(ep*(s-(1-c)*T)**2-c*M,row('1.8 2.2 2.5 2.95 4.27'))

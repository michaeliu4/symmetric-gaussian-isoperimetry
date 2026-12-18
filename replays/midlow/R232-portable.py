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
"12 0.2457 0.2592 0.95 0.327 0.4897 1.045 0.549 0.676 0.964 0.15 0.1086 0.382 0.148 7.05 -2.055963 5.170201 3.45879 3.146475 3.086218 0.357733 1.682787 0.271343 0.162637 0.146416 -3.537367 21.106907 0.070798 0.906947 3.866272 1.440739 1.288376 1.382459 49.241603",
"11 0.251 0.2682 0.944 0.35 0.4886 1.045 0.564 0.676 0.962 0.16 0.1115 0.41 0.159 6.76 -2.054273 5.030064 3.390991 3.119612 3.010002 0.402425 1.606718 0.271728 0.175412 0.156739 -3.364815 15.676824 0.091094 0.828493 3.858517 1.55012 1.34746 1.420142 37.245178",
"12 0.226 0.2695 0.942 0.374 0.4881 1.19 0.664 0.636 0.967 0.24 0.15 0 0 7.07 -3.520373 5.256724 3.744165 3.182538 3.204999 0.437919 1.60656 0.272635 0.194323 0.182632 -3.155807 48.524913 0.10717 0.761081 3.721487 1.67726 1.627721 1.298379 120",
"11 0.226 0.2777 0.936 0.396 0.4871 1.19 0.687 0.636 0.966 0.24 0.16 0 0 6.78 -3.241884 5.24282 3.701024 3.124216 3.135943 0.491115 1.572581 0.272472 0.215771 0.198232 -3.07532 47.790823 0.117113 0.685335 3.365354 1.80128 1.750303 1.289395 120",
"12 0.226 0.28846 0.922 0.496 0.4846 1.21 0.725 0.636 0.967 0.485 0.24 0 0 7.12 -3.932204 6.293542 3.875912 3.272396 3.270488 0.53363 1.898419 0.26971 0.287108 0.28581 -2.432569 31.368763 -0.00334 0.71238 2.964462 1.936765 1.742592 0.896432 77.302709",
"11 0.226 0.30124 0.907 0.566 0.4822 1.21 0.766 0.636 0.966 0.543 0.24 0 0 6.85 -3.321426 5.64756 3.96157 3.359967 3.396507 0.595106 1.609505 0.269247 0.281474 0.270853 -1.977158 48.704052 0.166513 0.538022 2.721293 2.014683 1.870529 0.770216 120"
]
for args in data:
    tie,a0,a1,m,nu,g,ep,ev,sg,T,D,dlo,ell,dm,cut,ga1,ga2,z,be,j,p,c,A,s,u,al,t,rho,ga0,th,q,xi0,tau,eta=row(args)
    l,U,w=row(".28985 .29381 .75" if tie==12 else ".30281 .30731 .78")
    bias,mu,sp,vr=row(".35 1.62 .156 3.71")
    Cang,hc=row("3.26 .64")
    a=a0+(a1-a0)*X;b=l+(U-l)*Y
    ga=ga0-ga1*(a-a0)-ga2*(b-l);xi=xi0*(a0/a)**2
    y=a/b; B=a*b;  la=b*b; Z=w/b
    r=Cang/(row("23.76")[0]*A); h=b*hc/(row("23.76")[0]*A)
    zz=(h+b*nu)**2/(4*r)
    jj=2-(c*T**2-1)**2/mu
    K=1+c-r; ep0=r*(2-B)-c*b*ep
    J0=-c*b*bias+(1-r)*B+A*la*(row("4.94")[0]-2*tau)+T*h+zz
    J1=(1-r)*B*m*m+A*la*(row("5.94")[0]*jj-2*tau)+2*zz-c*b*ev-(2*r*B*T+2*h+b*nu)**2/(4*ep0)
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
 d,v0=row("17 .2425" if ell else "23 .2085")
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

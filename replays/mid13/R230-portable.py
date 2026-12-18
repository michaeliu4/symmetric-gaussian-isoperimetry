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
    
for args in [".2389 .2515 .955 .310 .4903 1.09 .55 .67 .967 .145 .104 .385 -2.057205 5.473749 3.487005 3.189593 3.124483 0.339572 1.751237 0.269782 0.151064 0.137676 -3.561615 16.035293 0.070729 0.99896 3.857193 1.41648 1.295297 1.382395 37.065352",".220 .262 .940 .393 .4879 1.18 .67 .630 .969 .358 .145 0 -3.575263 5.200301 3.728279 3.224823 3.276552 0.404108 1.632805 0.270862 0.181138 0.172354 -2.52036 50.318097 0.112277 0.814154 3.715196 1.601265 1.593919 1.002152 120.210722"]:
    a0,a1,m,nu,g,ep,ev,sg,T,D,dlo,ell,ga1,ga2,z,be,j,p,c,A,s,u,al,t,rho,ga0,th,q,xi0,tau,eta=row(args)
    l,U,w,bias,mu,sp,cut,vr=row(".27842 .28194 .702 .35 1.65 .126 7.40 3.25")
    Cang,hc=row("3.26 .64")
    a=a0+(a1-a0)*X;b=l+(U-l)*Y
    ga=ga0-ga1*(a-a0)-ga2*(b-l);xi=xi0*(a0/a)**2
    y=a/b; B=a*b;  la=b*b; Z=w/b
    r=Cang/(row("23.92")[0]*A); h=b*hc/(row("23.92")[0]*A)
    zz=(h+b*nu)**2/(4*r)
    jj=2-(c*T**2-1)**2/mu
    K=1+c-r; ep0=r*(2-B)-c*b*ep
    J0=-c*b*bias+(1-r)*B+A*la*(row("4.98")[0]-2*tau)+T*h+zz
    J1=(1-r)*B*m*m+A*la*(row("5.98")[0]*jj-2*tau)+2*zz-c*b*ev-(2*r*B*T+2*h+b*nu)**2/(4*ep0)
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
    if ell: check(D2at(row(".139")[0]),"D2mid")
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
l,U,bias=row('.27842 .28194 .35')
for inp in ['.2389 .2515 .955 .310 .4903 1.09 .55 .967 .145 .2357 18', '.220 .262 .940 .393 .4879 1.18 .67 .969 .358 .2041 24']:
 a0,a1,m,nu,g,ep,ev,T,D,v0,d=row(inp)
 q=1-U*a1
 assert v0**2*d<1 and T*T>1-l*a0
 z=1-(2+U*a1+U**2*r('.39')*D)*g+l*l*(3*g*g-g)
 assert z>0
 ip,it=row(".39 .644")
 m0=down(q-U**2*D*(ip+(up(ip)+up(it/q))**2/2))
 jt=(2/r("1.65")+1/r("2.67"))*(r("3.26")*it+r(".215")*ip)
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
 bern(ep*(s-(1-c)*T)**2-c*M,row('1.8 2.3 2.8 4.27'))

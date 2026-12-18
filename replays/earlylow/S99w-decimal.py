# S99w: exact dual certificate. Uses V239 signs plus T229's endpoint criterion.
from sympy.polys.fields import field
from sympy import QQ, Rational
def Qexact(*args): return QQ.convert(Rational(*args))
from math import comb
Kxy,X,Y=field('X,Y',QQ)
def row(v):return [Kxy(Qexact(str(x))) for x in v]
def check(f):
    u,v=f.numer,f.denom
    if v.get((0,0),0)<0:u,v=-u,-v
    def aff(w):
        L=w.get((1,0),0);R=w.get((0,1),0)
        for (i,j),a in w.items():
            if i+j<2 or a>=0:continue
            if i:L+=a
            else:R+=a
        return w.get((0,0),0)+min(L,0)+min(R,0)
    def bern(w):
        n,m=w.degrees()
        return min(sum(a*Qexact(comb(i,k),comb(n,k))*Qexact(comb(t,j),comb(m,j)) for (k,j),a in w.items() if i>=k and t>=j) for i in range(n+1) for t in range(m+1))
    assert aff(v)>0 or bern(v)>0
    z=aff(u)
    if z<=0:z=bern(u)
    return float(z/v[(0,0)])
rows=[[9,0.3,0.333,1.047,0.475,0.76,0.54,0.87,0.92,0.63,0.33,4.4,3.74779,3.20486,3.11033,0.68679,1.42048,0.27181,0.49248,0.39042,-2.97735,12,0.0828,0.43582,4.25,1.84074,1.35469,0.94323,30.43617,2.91021,5.02297],[9,0.288,0.3,0.8,0.481,0.52,0.465,0.9,0.86,0.56,0.33,3.62,3.526,2.88976,2.92517,0.51354,1.82063,0.27244,0.27588,0.23776,-3.544,12,0.08076,0.87076,4.25,1.66382,1.34324,1.47022,30.58264,5.75032,5.39911],[9,0.282,0.288,0.647,0.485,0.46,0.39,0.93,0.86,0.51,0.33,3.3,3.38399,2.88281,2.89635,0.50775,1.58507,0.27159,0.20511,0.1757,-3.60067,7.04905,0.1317,0.96768,4.25,1.71711,1.33645,1.51802,17.91933,3,4.94273],[10,0.287,0.316,0.97,0.478,0.58,0.49,0.89,0.96,0.61,0.33,4,3.62717,3.0486,3.00174,0.5381,1.52486,0.2729,0.37009,0.32612,-3.46596,12,-0.02186,0.63522,4.25,1.64138,1.31374,1.14067,29.05976,2.86025,5.35303],[10,0.28,0.287,0.735,0.484,0.46,0.41,0.926,0.89,0.54,0.33,3.42,3.57757,2.86931,2.96253,0.45538,2.17954,0.27155,0.28581,0.25915,-4.22749,12,-0.00983,1.11223,4.25,1.4963,1.31951,1.76948,28.41269,8.80518,6.13897],[10,0.273,0.28,0.65,0.485,0.44,0.38,0.935,0.9,0.51,0.33,3.26,3.34145,2.94739,2.95446,0.455,1.65213,0.27187,0.19779,0.17441,-3.74773,4.70156,0.1151,1.04243,4.25,1.58409,1.30251,1.52226,11.16525,3,4.99006]]
for it,args in enumerate(rows):
    key=args[0];d=key+4
    a0,a1,w,g,el,nu,m,ep,ev,shift,vr,z,be,j,p,c,A,s,u,al,t,rho,ga0,th,q,xi0,tau,eta,da,db=row(args[1:])
    l,U=row([.3349,.341] if key==9 else [.31766,.3229])
    T,hc,mu,sg,om,Cang=row([[.949,.951,.952,.954,.955,.956][it],.54,1.58,.684,4.9,2.66])
    cc=row([.08 if it in [0,3] else 1])[0]
    v0=row([.2773 if key==9 else .2672])[0]
    n=Kxy(1) if it in [0,3] else nu
    Aplus=a1
    assert check(T*T-1+l*a0)>0
    assert check(1-v0*v0*d)>0
    delta=(Aplus+shift+T*v0)**2/(4*v0)-v0*m*m
    assert check(ev-T*delta-delta**2/(4*ep))>0
    sh=row([1.50])[0]
    assert check(4*m*ep-n*T*T-(sh+T)*(sh-a0-shift))>0
    assert check(sh-T-T*(1-a0*(sh+l)))>0
    M=m+(T-m)*X
    s_ang=sh+(1/a0-l-sh)*Y
    cs=1-a0*(s_ang+l)
    f=ep*(s_ang-M+M*cs)**2-cs*(s_ang-M)*(n*M*M+(s_ang+M)*(s_ang-a0-shift))
    vals0=[]
    for idx in range(4):
        S=sh+(1/a0-l-sh)*(Y+idx)/4;cs=1-a0*(S+l)
        Gm=ep*(S-M+M*cs)**2-cs*(S-M)*(n*M*M+(S+M)*(S-a0-shift))
        vals0.append(check(Gm))
    print('ang',it,vals0);assert min(vals0)>0

    a=a0+(a1-a0)*X;b=l+(U-l)*Y
    angcost=(c*T*T-cc)**2
    y=a/b; B=a*b; D=d*a*a+B-1; la=b*b; Z=w/b
    ga=ga0-da*(a-a0)-db*(b-l);xi=xi0*(a0/a)**2
    r=Cang/(4*om*A); h=b*hc/(4*om*A)
    zz=(h+b*nu)**2/(4*r)
    jj=2-angcost/mu
    K=1+c-r; ep0=r*(2-B)-c*b*ep
    J0=-c*b*shift+(1-r)*B+A*la*(om-1-2*tau)+T*h+zz
    J1=(1-r)*B*m*m+A*la*(om*jj-2*tau)+2*zz-c*b*ev-(2*r*B*T+2*h+b*nu)**2/(4*ep0)
    C=2*z*(1+t)+2*al+2*t*be+al**2
    k=(c/(2*B)-A*tau*tau)/C
    aq=al**2+A*tau*tau/k
    zt=sg*t*q/(j/a+2*a/(j+B))
    ps=K*y*xi/(4*k*(B+j))
    xs=k*la/eta*(ps**2+22*ps*zt)
    gain=la*(K*y*xi/2-2*k*ps*B)-xs
    H=K*y*xi**2/(4*k)+4*z*(1+t)+6*al-B*(1+2*t)+aq*(4*rho+rho**2*(B-2))-2*sg*p*t/a+2*zt*j/a-eta*(B+2*j)
    V=-B*K*y*xi**2/(4*k)+aq-4*al*B-2*(1+t)*z*z-(2+4*t+2*eta)*a*a-aq*B*(2*rho+rho**2)+aq*rho**2*(1+D)+eta*(B+j)**2-J1/(k*la)+4*zt*a
    AA=A+k*((2+4*t+2*eta)*a*a+2*sg*p*t*b+aq*(1-rho)**2*B-4*zt*a+vr/eta*(zt**2+ps*zt/22))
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

    x0=1/(b*g);sp=w*w/(4-la)
    E4=E3+la/sg*(p1*x0-q1*x0*x0+e1/x0+s1)
    tx=4*(1+sp)*q1*e1/x0-(p1-(1-sp)*q1*x0)**2
    vals=[check(y) for y in [ep0,k,-H,-V,D2,D2+el*L2,E3,E4,tx]]
    print(it,vals); assert min(vals)>0

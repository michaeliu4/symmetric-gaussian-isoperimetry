# T189 quarter-next test, exact rational 2x2 comparison on a fixed moment section
from sympy.polys.rings import ring
from sympy import QQ
from math import comb
from fractions import Fraction
Rng,r=ring("r",QQ)
def Q(x):
    u=Fraction(str(x))
    return QQ(u.numerator,u.denominator)
def vec(A,B,C):
    return [A,B,C]
def out(v):
    a,b=v
    return [a*a,a*b,b*b]
def plus(A,B):
    return [a+b for a,b in zip(A,B)]
def dif(A,B):
    return [a-b for a,b in zip(A,B)]
def scale(A,c):
    return [a*c for a in A]
def prod(A,v):
    a,b,c=A;x,y=v
    return [a*x+b*y,b*x+c*y]
def inv(A):
    a,b,c=A
    assert a>0 and a*c>b*b
    return scale([c,-b,a],1/(a*c-b*b))
def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]
t=Q(.218); R=Q(.645); h=Q(.114); k=Q(.18)
d=44; nh=(1-t*t-R*R)/(h*h); n0=d-2-nh
N=n0*R*h*h
x=t**3+R**3+nh*h**3
xi=(x-Q(.2582))/(Q(.38)-Q(.2582))
T=xi*(Q(1.35)-Q(.35)*xi)
Tp=(Q(1.35)-Q(.70)*xi)/(Q(.38)-Q(.2582))
z0=Q(.93)+Q(.03)*T
de=Q(.000001)
z=z0-de
a=z/(t+R+nh*h)
be=(z-Q(.25))/(z0-Q(.25))
ramp=Q(.18)+Q(.40)*be+Q(.30)*be**4
u=be**2*(1+(1-be)*ramp)
uz=(2*u/be+be**2*((1-be)*(Q(.40)+Q(1.20)*be**3)-ramp))/(z0-Q(.25))
X=Q(.09)*Tp*be
et=Q(.20)*u*(1-u)*(1-Q(.4)*u**5)
etp=Q(.20)*((1-2*u)*(1-Q(.4)*u**5)-2*u**5*(1-u))
F=-de*(Q(2.4)-(1-T)*(Q(.65)-3*de))
Fz=Q(2.4)+(1-T)*(-Q(.65)+6*de)
Fx=-Q(.09)*Tp*Fz-3*Tp*de*(Q(.65)-3*de)
G=Q(.33)*Q(.73)**2/Q(.55)**3
g=lambda y:G*max(y-k,QQ.zero)**3
gp=lambda y:3*G*max(y-k,QQ.zero)**2
Qstar=R*g(R)
cap=N*R*g(R)/(R-h)**2*(3/(R-k)-2/(R-h))
mu=Q(.04675);sig=Q(.006)
assert 0<cap<Qstar and Q(.171)<a<Q(.172)
print('x,a,M,N,cap',*[float(v) for v in (x,a,d*a*a,N,cap)])
def spec(b,df,s):
    dt=1/(1-b*s*t)
    hh=-Q(.35)*(1-Q(.25)*s)
    fh=Q(.67)
    ph=fh**2+Q(.35)**2*(1-Q(.125)*s)
    fl=Q(.22)
    fd=-Q(.45)-Q(.12)/s
    hl=-Q(.155)-Q(.47)*s
    hd=Q(.195)-Q(.27875)*s
    pl=Q(.128)-Q(.024)*s+Q(.1039)*s*s+df
    nu=Q(.984)-Q(1.35)*(1-s); nr=Q(1.35)*s
    A=u*(Q(.128)-Q(.048)*s+Q(.3117)*s*s+df)+(1-u)*(fh**2+Q(.35)**2*(1-Q(.25)*s))-et-(fh+u*(fl-fh))**2-dt*(hh+u*(hl-hh))**2
    H=u*pl+(1-u)*ph-et-z*F-sig
    L=uz*(pl-ph-etp-2*((fh+u*(fl-fh))*fd+dt*(hh+u*(hl-hh))*hd))
    nn=uz**2*(fd**2+dt*hd**2)
    C=Fz-nn; E=X*L; J=2*X*nn+Fx; Dx=-X*X*nn
    P=Q(.30)+Q(.20)*s**8
    c=Q(.053)+Q(.10)*(s-Q(.94))-P*de
    cs=Q(.10)-Q(1.6)*s**7*de
    cx=-Q(.03)*Tp*P
    bs=b*s; zz=x*z-a; delta=s*s-1+bs*x
    A+=bs*zz*(2*c+s*cs)
    H-=c*((s*s-1)*z+a*b*s)
    L+=2*c*(s*s+bs*x)+s*delta*cs+bs*zz*P
    C+=delta*P
    E-=3*bs*(c*z+cx*zz)
    J+=3*(bs*c+delta*cx)
    return A,H,L,C,E,J,Dx,nu,nr
def coef(P,j,n):
    return sum(v*QQ(comb(j,i),comb(n,i)) for (i,),v in P.items() if i<=j)
def chop(y,m=10**9):
    return QQ(int(y*m),m)
def test(coeff,verbose=False):
    assert all(isinstance(x,type(QQ.one)) for x in coeff)
    coeff=[chop(x) for x in coeff]
    coeff[0]-=Q(1e-8);coeff[1]-=Q(1e-8)
    A,H0,L,C,E,J,Dx,nu,nr=coeff
    chi=J/(2*C)
    om=C*chi**2-Dx
    assert C>0 and om>0 and H0>nu*(t*g(t)+Qstar)+mu/3 and nu>0
    def endpoint(et):
        H=H0-nu*(Qstar+t*g(t)-et)
        A1=A-H-mu*(1+2*t*(x-t))
        def data(y,gt,gtp,div,star=False):
            D=H+mu*t*t+nu*gtp if star else 3*H+mu*(4*t*y-t*t)+nu*(gtp+2*div)
            B=nr*gt/2-nu*y*gtp
            C0=nu*y*y*gtp-nr*y*gt
            l=a-z*y; d=y*y-x*y
            return D,C0,[B+(L*l-(E+2*mu*t)*d)/2,-d],[-y,l+chi*d]
        mat=[A1,0,1/om]
        cost=[0,0,1/C]
        drive=[[1,0],[0,0]]
        for y,m,star in [(t,QQ.one,True),(R,QQ.one,False),(h,nh,False),(QQ.zero,n0,False)]:
            D,C0,bv,j=data(y,g(y),gp(y),0 if star else (g(y)-g(t))/(y-t),star)
            assert D>0
            cost=plus(cost,scale(out(j),m/D))
            mat=dif(mat,scale(out(bv),m/D));mat[0]+=m*C0
            for i in (0,1):drive[i]=dif(drive[i],scale(j,m*bv[i]/D))
        T0,T1=[prod(inv(cost),v) for v in drive]
        T0,T1=([chop(x,10**6) for x in v] for v in [T0,T1])
        m=plus(mat,[2*dot(T0,drive[0])-dot(T0,prod(cost,T0)),dot(T0,drive[1])+dot(T1,drive[0])-dot(T0,prod(cost,T1)),2*dot(T1,drive[1])-dot(T1,prod(cost,T1))])
        # Phi = p / den
        def rational(lo):
            if lo:
                denom=t-r
                D,C0,bv,j=data(r,Rng.zero,Rng.zero,Rng.zero)
                den=denom*D+2*nu*g(t)
            else:
                denom=Rng.one
                D,C0,bv,j=data(r,G*(r-k)**3,3*G*(r-k)**2,G*((r-k)**2+(r-k)*(t-k)+(t-k)**2))
                den=D
            nv=scale(out(plus(bv,[dot(T0,j),dot(T1,j)])),denom)
            nv[0]-=C0*den
            return nv,den
        lo,hi=rational(True),rational(False)
        def val(pair,y):
            P,den=pair
            return [u(y)/den(y) for u in P]
        f0,fh,fR=val(lo,QQ.zero),val(lo,h),val(hi,R)
        fp=scale(dif([p.diff(r)(h) for p in lo[0]],scale(fh,lo[1].diff(r)(h))),1/lo[1](h))
        X=scale(plus(dif(f0,fh),scale(fp,h)),1/h**2)
        Y=scale(dif(scale(dif(dif(fR,fh),scale(fp,R-h)),1/(R-h)**2),X),1/R)
        interp=plus(plus(fh,scale(fp,r-h)),scale(plus(X,scale(Y,r)),(r-h)**2))
        return m,interp,lo,hi
    tests=endpoint(QQ.zero),endpoint(cap)
    theta=scale(dif(tests[1][0],tests[0][0]),1/cap)
    IF=r*(r-h)**2*g(R)/(R-h)**2
    worst=[]
    for m,interp,lo,hi in tests:
        for low,pair,l,u,div in [(True,lo,QQ.zero,k,(r-h)**2),(False,hi,k,R,R-r)]:
            p,den=pair
            err=IF if low else IF-r*G*(r-k)**3
            Qs=plus(scale(tests[0][0],(R-r)*(r-h)**2*den),scale(dif(scale(plus(interp,scale(theta,err)),den),p),N))
            polys=[P.exquo(div).compose(r,l+(u-l)*r) for P in Qs]
            deg=max(P.degree(r) for P in polys)
            sg=[]
            for i in range(deg+1):
                m1,m2,m3=[coef(P,i,deg) for P in polys]
                assert all(isinstance(f,type(QQ.one)) for f in (m1,m2,m3))
                assert m1>Q(.0000038) and m3>Q(.002) and m1*m3-m2*m2>Q(4.6e-9)
                sg.append([float(m1),float(m3),float(m1*m3-m2*m2)])
            worst.append([min(row[j] for row in sg) for j in range(3)])
            if verbose:print(low,deg,sg)
    return [min(s[j] for s in worst) for j in range(3)]

def bez(b,df):
    n=13
    ctrls=[[QQ.zero]*10 for _ in range(n+1)]
    for i in range(n+1):
        X=QQ(i,n)
        s=Q(.94)+Q(.06)*X
        vals=scale([*spec(b,df,s),QQ.one],s*s*(1-b*s*t))
        P=Rng.one
        for j in range(n+1):
            if i!=j:P=P*(n*r-j)/(i-j)
        for j in range(n+1):
            ctrls[j]=plus(ctrls[j],scale(vals,coef(P,j,n)))
    # off-node check
    ss=Q(.955)
    exact=scale([*spec(b,df,ss),QQ.one],ss*ss*(1-b*ss*t))
    got=[sum(ctrls[i][j]*comb(n,i)*QQ(1,4)**i*QQ(3,4)**(n-i) for i in range(n+1)) for j in range(10)]
    assert got==exact
    for row in ctrls:
        assert row[-1]>0
        yield scale(row[:-1],1/row[-1])
for b in [Q(.25083),Q(.25342)]:
    for df in [Q(-.0756),Q(-.0705)]:
        vals=[test(s) for s in bez(b,df)]
        print("sign",float(b),float(df),len(vals),*[min(col) for col in zip(*vals)],flush=True)

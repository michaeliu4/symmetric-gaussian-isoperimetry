"""Exact arithmetic for the dimension cap. Python 3.10+, standard library."""
from fractions import Fraction as F
from math import comb, factorial, isqrt, prod
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run without -O")

def row(s): return list(map(F,s.split()))
def up(x): return F((10**7*x).__ceil__(),10**7)
def low(x): return -up(-x)
def root(x): return F(1+isqrt(x.numerator*10**14//x.denominator),10**7)

# Polynomials in u and w. Monic division below uses only powers of 1+u^2.
class Poly(dict):
    def __add__(p,q):
        z=Poly(p)
        for k,v in poly(q).items(): z[k]=z.get(k,0)+v
        return Poly({k:v for k,v in z.items() if v})
    __radd__=__add__
    def __neg__(p): return Poly({k:-v for k,v in p.items()})
    def __sub__(p,q): return p+-q
    def __rsub__(p,q): return q+-p
    def __mul__(p,q):
        q=poly(q)
        z=Poly()
        for (i,j),x in p.items():
            for (k,l),y in q.items():
                a=(i+k,j+l)
                z[a]=z.get(a,0)+x*y
        return z+0
    __rmul__=__mul__
    def __pow__(p,n):
        assert n>=0
        return prod([p]*n,start=poly(1))
    def __truediv__(p,q): return p*(1/F(q))
    def divide(p,n):
        for _ in range(n):
            z=Poly()
            while p:
                i,j=max(p)
                assert i>=2
                term=Poly({(i-2,j):p[i,j]})
                z=z+term
                p=p-(1+u*u)*term
            p=z
        return p
def poly(x): return x if isinstance(x,Poly) else Poly({(0,0):F(x)})
u=Poly({(1,0):F(1)})
w=Poly({(0,1):F(1)})

@lru_cache(None)
def transform(n,a,b):
    return [[sum(F(comb(i,k)*comb(j,k),comb(n,k))*a**(j-k)*(b-a)**k
                 for k in range(min(i,j)+1)) for j in range(n+1)]
            for i in range(n+1)]
def bern(p,a,b,c=0,d=1):
    n=max(i for i,j in p)
    m=max(j for i,j in p)
    t=transform(n,a,b)
    s=transform(m,c,d)
    return min(sum(x*r[i]*v[j] for (i,j),x in p.items()) for r in t for v in s)

def angular():
    for omega,c,cut in map(row,['2 1.611 .476','3.2 2.10 .420','9 5.59 .350']):
        # Homogenized entries of G170 with the G173 multiplier.
        d=1+u*u
        T=2*u
        H=1-u*u
        X=T**3+w*H**3
        Y=H*d*d-X
        f=T*(T-w*H)
        D=3*c*d*d-omega*T*T
        L=(c+omega)*d*d-2*omega*T*T
        N=T*(L+omega*T*T)
        A=c*d**6-9*H*H*f*f
        B=-N*d**4+9*H*H*f*X
        E=-(N+omega*T*T*H)*d**4-9*H*H*f*Y
        G=D*d**6-(1-w)*H*H*(L*d**4+9*X*X)
        J=-H*H*((L+omega*T*H)*d**4-9*X*Y)
        K=(D+4*omega*T*H)*d**6-w*H*H*((L+2*omega*T*H)*d**4+9*Y*Y)
        det=A*(G*K-w*(1-w)*J*J)-(1-w)*B*B*K-w*E*E*G+2*w*(1-w)*B*E*J
        minors=[A,(A*G-(1-w)*B*B).divide(6),det.divide(12)]
        mins=[]
        for p,n,m in zip(minors,[12,16,20],[2,3,3]):
            assert max(i for i,j in p)==n and max(j for i,j in p)==m
            mins.extend(bern(p,lo,hi,F(1,8)) for lo,hi in [(0,cut),(cut,1)])
        assert min(mins)>{F(2):F("1.35"),F("3.2"):F("1.92"),F(9):F("5.58")}[omega]
        print('angular',omega,c,'all minors above',low(min(mins)))

# Each row contains b0,P,Y,A,B+,V,l,sqrt(l) upper,mu+,m-,delta0,f*,beta,rho,tau,t.
rows=list(map(row,[
    '.25083 .254 .643 .162 .0405 .2661 .89 .944 .420 .940 .322 .102 .166 .094 .43 .43',
    '.25910 .262 .602 .156 .0405 .1875 1.28 1.132 .390 .950 .361 .101 .165 .095 .41 .39',
    '.267 .283 .566 .152 .0405 .1191 1.26 1.123 .380 .950 .392 .098 .161 .097 .40 .37']))
def atan(x,n): return sum(F((-1)**i,(2*i+1)*x**(2*i+1)) for i in range(n))
pl,pu=16*atan(5,22)-4*atan(239,23),16*atan(5,23)-4*atan(239,22)
assert F('3.14159265')<pl<pu<F('3.14159266')
spl,spu=row('1.77245385 1.77245386')
assert spl**2<pl<pu<spu**2
def ties():
    roots=[
        (16,'.548023 4.0017623963 4.0017623966 4.1273841644 4.1273841647',
            '.548024 4.0017641880 4.0017641885 4.1273859561 4.1273859566'),
        (15,'.549663 3.8749198365 3.8749198369 4.0047020485 4.0047020489',
            '.549664 3.8749216296 3.8749216301 4.0047038416 4.0047038421'),
        (14,'.551483 3.7437997405 3.7437997409 3.8781847740 3.8781847745',
            '.551484 3.7438015351 3.7438015357 3.8781865687 3.8781865692'),
        (13,'.553517 3.6079374458 3.6079374463 3.7474519881 3.7474519887',
            '.553518 3.6079392422 3.6079392429 3.7474537845 3.7474537852')]
    def chi(k,r,degree):
        coef=F(1,prod(range(k-2,0,-2)))
        if k%2:
            cl,cu=row('.79788456080286535587989211986876 .79788456080286535587989211986877')
            assert cl*cl*pu<2<cu*cu*pl
            coef*=cl if degree%2 else cu
        vals=[(-r*r/2)**j/factorial(j) for j in range(degree+1)]
        assert sum(vals)>0
        return (coef*r**k*sum(z/(k+2*j) for j,z in enumerate(vals)),coef*r**(k-1)*sum(vals))
    for k,lo,hi in roots:
        b,P,Y,*_=rows[min(16-k,2)]
        for side,s in enumerate([lo,hi]):
            m,t,T,r,R=row(s)
            assert t*t>k and r*r>k
            assert chi(k,t,80)[0]<m<chi(k,T,79)[0]
            assert chi(k+1,r,80)[0]<m<chi(k+1,R,79)[0]
            if side:
                assert chi(k+1,R,79)[1]>chi(k,t,80)[1]
                assert T-(k-1)/T<P
                assert 1/(R*R-k)>Y+rows[min(16-k,2)][10]
            else:
                assert chi(k,T,79)[1]>chi(k+1,r,80)[1] and r-k/r>b
    print('four knots: CDF, crossing, pressure and reciprocal-radius bounds proved')

def trace(b,P,L):
    y=(2/b**2+L)/50
    B=(2+P**2*L)/50
    assert b*b*L<1 and P*P*L<1
    V=lambda t:1-49*b*b*t+48*b*b*t*t
    return tuple(map(up,[y,b*y,B,max(V(2/b**2/50),V(y))]))

def bootstrap():
    for i,rec in enumerate(rows):
        b,P,Y,A,B,V,l,lam,mu,m,*_=rec
        L=up((1+F('.92')/b)/2)
        assert F(4,3)/(2-F('.283')*root(F(5))/(1+F('.283')*root(F(5)))) < F('.92')**2
        mu0=F(1)
        g=F(0)
        for j in range(40):
            y,a,B0,V0=trace(b,P,L)
            Q=1-B0-P**2*L
            g=max(g,low(Q/(3-Q)))
            assert g>0 and Q>0
            C=F('2.10')/F('5.12')
            H=P*F('.766')/F('5.12')
            J=H+B0+F('2.56')*P**2/(2-F('1.25')*P)+(H+P*mu0+C*B0)**2/(4*C*(1-B0/2))-C*b*b/4
            # The result holds at every L' from zero to the current upper bound L.
            assert J>0
            T=up((F('.4')*V0+J*L)/(1-C))
            c=up(a+root(T/g))
            assert P*c<1
            g=max(g,low(1/(2+(1-Q)/(1-P*c))))
            L=min(L,up(T/(1-P*c)))
            mu0=min(mu0,up((P*(T+y)+F(4,27))/Q))
        print('iteration',i+1,'upper (L,T,mu,c)',L,T,mu0,c,'lower g',g)
        table=[row('.415 .313 .420 .970 .478 .932'),row('.279 .219 .386 .829 .481 .940'),row('.186 .149 .371 .706 .483 .944')]
        assert all(x<y for x,y in zip([L,T,mu0,c],table[i][:4]))
        assert g>table[i][4] and Q>table[i][5]
        if i==0:
            assert L<F('.415') and T<F('.313') and Q>F('.932') and g>F('.478')
            assert y<F('.645') and a<F('.162') and B0<F('.041') and 1/(1-P*c)<F('1.33')
            L=up(l*T) # uses the rank-16 lemma
        else:
            assert 1/(1-P*c)<l
        y,a,B0,V0=trace(b,P,L)
        assert y<Y and a<A and B0<B and V0<V and mu0<mu
        assert 1-B0-P**2*(L+(root(L)+root(T/(1-B0)))**2/2)>m*m

def qmin(values):
    a,p,n=values
    d=(p+n)/2-a
    assert d>0
    return a-(p-n)**2/(16*d)

def rank16():
    P,B,A,T,L,g,U,Z,c,eta,R=row('.254 .041 .162 .313 .415 .478 .445 .261 .73 .20 .338')
    Q=F('.932')
    assert U*A+root(U*P*T)<Z and P*T/(c*(c-A)**2)<R
    assert root(L)<F('.645')
    for r in [0,R]:
        def gap(x):
            v=(F('.645')+x)**2/2
            N=(F('2.611')*(T-(1-B)*x*x)+P*(L+F('.645')*x))/F('1.6825')
            return 1-P*N/(g*U)*((U+g*P)/c-r)-((Q-P*P*v)*r/(1-eta)+P*P*v*(1-r)/eta)/(Q-Z)
        assert qmin(map(gap,map(F,[0,1,-1])))>F('.04')
    # Relative tails, at the single rank-16 strip.
    assert 2*F('.645')*(1-F('.03125'))+B*L<F('1.30')
    assert (F('.645')-g)>0
    v=(root(F('1.33'))+root(1/(1-B)))**2/2
    N=(F('2.611')+4*P*(F('1.33')+root(F('1.33')/(1-B))))/F('1.6825')
    assert (root(N)+root(2*v))**2<20
    assert (1+(2*F('.645')-g)*20*P**2)/g+F('1.33')*P**2<5
    assert 5/(F('.89')*F('.25')**2)<90
    J=F('2.89')
    k=24
    eps=F('1.30')/(2*k-F('.646'))
    assert eps>A*A and 10*P*P<F('.646')
    rate=F('.975')/(2*eps)
    H=F('1.69')
    assert H>k/rate
    e=sum((rate*(J-H))**i/factorial(i) for i in range(51))
    c1,c2,c3=row('.00008 .000016 .000005')
    for j,Cj in enumerate([c1,c2,c3],1):
        val=(J/H)**k/(e*eps*J*(H-k/rate))*sum(F(comb(k-1,i)*factorial(i+j))/(J**i*rate**(j+i+1)) for i in range(k))
        assert val<Cj
    # Numerical ranges, R245.
    m=F('.47')/4
    assert c/(1-P*c)/m<9
    r=F('.17')
    polycap=m*(1+u*u-u/4)*(F('.86')-u+r)**2-u*(1-u/4)*(F('.86')-u-r)**2
    assert min(bern(polycap,0,F('.32')),bern(polycap,F('.32'),c))>0
    # Quadratic tilt and costs.
    mu,z,h=row('.388 .37 .5')
    s=1+mu*(1-z)
    q2=2*s*mu*z+mu**2*((z*z+h*h)*u*u-2*(1-2*z+h+(2*z-h)*u)**2-h*h*J)
    assert q2[2,0]>0 and q2[1,0]**2<4*q2[2,0]*q2[0,0]
    tau=P*c
    pure=mu*mu*tau/2*((1-z)**2+h*h*J+z*z*(1-z)**2/(h*h-z*z))
    tail=90*mu**2*h**2*((J*J*c1+2*J*c2+c3)/4+tau*P**2*(J*c1+c2))
    assert tail<F('.0007')
    m0=pure+mu*(h-z)*P*(F('.86')-F('.125'))-s*mu*z*F('.03125')
    assert m0<F('.027')
    D=F('1.4')
    DG=tau*D+(B-F('.47')/16)*F('.40')
    assert DG<F('.27') and (DG+B*D)/2<F('.161')
    wt=F('.051')
    for G,X in [(0,0),(tau*D,0),(tau*D,tau*D)]:
        Y=tau*(D-G)
        V=F('1.018')*(D-G)/F('.47')
        U1=A**2*(G-X)+A**4*V/4
        U2=F('2.5')*Y+P**2*X/4
        W=(F('1.5')*Y+X)/4+B*X/2+A*A*(G-X)/2+(U1/wt+wt*U2)/2
        assert W<F('.168')
    m0=F('.027')
    charge=mu*F('.161')+m0+root(mu**2*F('.168')+2*mu*m0*F('.161')+m0*m0)
    assert charge/2<F('.131') and s*s-1-tail-charge/2>F('.40')
    assert 1/(1-tau)/(1+F('.4')*(1-B)**2*(1+F('.47')/16)**2)<F('.89')
    print('16/17: spectral, relative-tail, tilt, covariance and ratio checks passed')

def lower_exp(v):
    assert abs(v)<1
    return sum(v**j/factorial(j) for j in range(12))

def kernel():
    # R156 scalar concavity and S98zy tilted derivative.
    cj=lambda i:F(2,(i+2)*(i+3))
    co=[F(2*(j+1)*(j-6),9*(j+3)*(j+4))+sum(cj(i)*cj(j-i) for i in range(j+1)) for j in range(6)]
    assert co[:2]==[0,0] and min(co[2:])>0
    A,P=row('.164 .283')
    for R,limit in [(2,F('.55')),(3,F('.37'))]:
        gamma=P*(3*spu*root(F(1,2*R))/4+2*A/R)+A*(15*root(2*pu/R**3)/8+6*A/R**2)
        assert gamma<limit
    def moment(n):
        if n%2: return F(factorial((n-1)//2),2)
        return spu*prod(F(2*j+1,2) for j in range(n//2))/2
    assert sum((-F('.22'))**j*moment(j+2)/(2*factorial(j)) for j in range(7))<F('.1738')
    m=8/(3*spl)
    assert (3*spl/64*lower_exp(-P*m+A*(8/(3*spu))**3/(3*(1+F('.75')*A*m)))
           /(1+2*A*m/3)**2)>F('.046')
    assert F('.812')/3+A*F(2,27)<F('.288') and F('1.188')**2<pl*9/20
    # R187 transported density, in a shorter two-range form.
    D=36+6*u
    T=(1+u/3)*D+u*u
    # J = 1/T0 + u
    assert min((T**3-D**3-u*T*D**2).values())>=0
    for e in [F('1.05'),F(2)]:
        p=(1+e*u)*T*(T*T-D*D)-2*(D+u*T)*(D*D+u*T*D-T*T)
        if e==2: assert min(p.values())>=0
        else:
            assert all(i==2 or x<0 for (i,j),x in p.items())
            assert sum(v*F('.58')**i for (i,j),v in p.items())>0
    assert F('1.05')**2*F('.58')*A/2/(1+F('1.05')*F('.58'))<F('.046')
    assert F('.58')/A*(F('.25')+F('.58')/A)/3>4
    # q-tangent remainder of the transported majorant.
    r,c=row('1.4142 .204')
    assert r*r<2 and 2*F('1.253315')**2>pu
    X,Y=1+u*u,1-u*u
    Z=X+r*Y
    def J(j):
        # (j*t^(j+2)-(j+2)*t^j+2)/(t-1)^2
        ph=[2*(i+1) for i in range(j)]+[j]
        assert sum(v*u**i for i,v in enumerate(ph))*(u-1)**2==j*u**(j+2)-(j+2)*u**j+2
        return sum(v*X**(5-j+i)*(r*Y)**(j-i) for i,v in enumerate(ph))/(2*r**(j+2))
    cost=(Y+2*u)*Y*(F('1.253315')*(J(1)+c*c*J(3)/2+c**4*J(5)/8)
                     -c*X**3*Z**2/4-c**3*(X*X+Y*Y)*X*Z**2/12)
    for a,b,h in map(row,['0 .25 .1325','.25 .5 .1325','.50 .72 .1325','.72 1 .1145']):
        assert bern(h*X**5*Z**2-cost,a,b)>0
    assert 2*F('.72')<3*(1-F('.72')**2)
    # Jensen moments in the three lower comparisons.
    assert 3*spu/4<F('1.33') and 15*spl/8>F('3.323') and 16/(5*spl)<F('1.806')
    assert 2/spl<F('1.129') and 4/spu>F('2.256')
    for b,P,Y,A,B,V,l,lam,mu,m,delta,fs,beta,rho,tau,t in rows:
        a=F('3.323')
        assert lower_exp(-F('1.33')*P+a*A/(3*(1+F('.75')*A*6/a)))/(6*(1+F('.75')*A*F('1.33'))**2)>fs
        v=F('1.806')*P
        assert (15*spl/144*lower_exp(-v)/(1+F('.75')*v)**4
                -3*spu/16*root(1/F('1.175')**5))>-2*rho
        edges=[b/2+(P-b/2)*i/128 for i in range(129)]
        for h,H in zip(edges,edges[1:]):
            a=F('2.256')
            ex=-P*F('1.129')+b*h*F('.75')+(1-P*H)*h*a/(3*(1+F('.75')*H*F('3.75')/a))
            assert spl/8*lower_exp(ex)/(1+2*H*F('1.129')/3)>beta
    print('kernel: scalar concavity, transformed density, tangent, Jensen bounds passed')

def terminal():
    for b,P,Y,A,B,V,l,lam,mu,m,delta,fs,beta,rho,tau,t in rows:
        assert lam*lam>l and F('.766')*P>F('5.59')*b*b/4
        assert fs*b/2>F('.012') and 1-B>F('.979')**2
        assert beta>rho and B*l<1 and 0<delta<F('.5')
        def polys(r,v,sigma):
            H=l+lam*r
            K=1-(1-B/2)*r*r+B*lam*r-b*b*l/4
            def angular_cost(omega,c,eta,t0):
                tw=F('3.2')*t0/omega
                return (tw*(c*K+F('.766')*P*H)/2+
                        eta**2*P**2*l/(tw*(2-F('1.25')*P))+eta*P*mu*lam*r)
            C=F('6.4')*tau*(1-B*l-angular_cost(F('3.2'),F('2.10'),1,tau))
            E=4*V*(C/(F('6.4')*t)+v*angular_cost(9,F('5.59'),F(1,4),t))/(3*(1-B))
            E-=v*V*(1-B*l)/(3*(1-b*b/2))
            H0=v*V*H+Y*((B*C+v*P**2*(l+(lam+r)**2/2)*V)/(1+m)+v*P**2*l*V/F('1.979'))
            D=delta*(1-P*P)*C-sigma*v*V-(1-sigma)*E
            gap=fs*D+(delta*b*(beta-rho*delta)+F('.046')*b**3/4)*C-P*(F('.1618')*l*v*V+F('.1325')*H0)
            return C,D,gap
        vals=[]
        for v in [0,1]:
            for sigma in [0,F('.275')]:
                vals.append([qmin(q) for q in zip(*(polys(F(r),v,sigma) for r in [0,1,-1]))])
        mins=[min(z) for z in zip(*vals)]
        floors=[row('1.068 .0887 .000666'),row('.856 .1371 .003421'),row('.790 .1923 .014781')]
        idx=[v[0] for v in rows].index(b)
        assert all(x>y for x,y in zip(mins,floors[idx]))
        print('terminal',b,'minima rounded down in millionths:',*[int(x*10**6) for x in mins])

if __name__=='__main__':
    angular()
    ties()
    bootstrap()
    rank16()
    kernel()
    terminal()

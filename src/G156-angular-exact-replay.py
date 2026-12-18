# Rational replay of R187: Jensen over log-moment packets.
from fractions import Fraction as F
from math import comb
from functools import lru_cache
def down(x): return x*10**15//1*F(1,10**15)
def up(x): return -down(-x)
@lru_cache(None)
def logc(t):
    v=(t-1)/(t+1)
    assert abs(v)<=F('.89')
    return down(2*sum(v**(2*i+1)/(2*i+1) for i in range(160)))
assert 2*F('.89')**321/(321*(1-F('.89')**2))<F('1e-15')
def primitive(y,a,n,lower):
    t=1+a*y
    k=(y**(n+1)-(-1/a)**(n+1))/(n+1)
    radius=F('3e-15')
    return (k*logc(t)+(-1 if lower else 1)*abs(k)*radius
      -sum(comb(n,j)*(-1)**(n-j)*t**(j+1)/(j+1)**2
           for j in range(n+1))/a**(n+1))
def expmin(g):
    assert 0<=g<30
    h=f=1
    for i in range(1,33):
        h=h*g/i
        f+=h
    return down(1/(f+h*g/33/(1-g/34)))
def gain(l,u,p,z,P,s):
    U=l*(P-l) if P<=2*l else P**2/4
    m=(l*z-F('.10'))**2/((F('1.32')-z*z)*l)
    assert 0<m<P
    def packet(L,R,h,clip):
        n=0 if clip else 4
        a=-u if h<0 else l
        t0=-l if h<0 else u
        t1=-m if h<0 else P
        t0*=F('.8'); t1*=F('.8')
        den=(R**(n+1)-L**(n+1))/(n+1)
        M=lambda j:(R**(n+j+1)-L**(n+j+1))/(n+j+1)/den
        D=(1+t0*R)**2*(1+t1*R)
        E=1+(2*t0+t1)*M(1)+(t0*t0+2*t0*t1)*M(2)+t0*t0*t1*M(3)
        deno=U if clip else 4*E+U*M(4)*(1-1/(2+U*R**4/4/D))
        I=(primitive(R,a,n,True)-primitive(L,a,n,False))/den
        g=(a*M(1)-I)/a**2+M(2)/(2*s**2)
        g+=F('.10')/s*M(1) if h>0 else -F('.065')/s*M(1)+F('.065')**2/2
        return down(4*(F('.514') if h<0 else F('.596'))*den*expmin(up(g))/deno)
    def arc(L,R,h,clip):
        pts=[F(L)]+[F(j,5) for j in range(1,20) if L<F(j,5)<R]+[F(R)]
        return sum(packet(a,b,h,clip) for a,b in zip(pts,pts[1:]))
    return arc(0,1/p,-1,False)+arc(1/p,F('.94')/u,-1,True)+arc(0,4,1,False)

for row in ('.30 .325 .44 .83 .56','.30 .325 .56 .83 .69','.325 .35 .49 .83 .60','.325 .35 .60 .83 .705','.35 .38 .545 .83 .63','.35 .38 .63 .83 .725'):
    l,u,p,z,P=map(F,row.split())
    print(row, float(p-(p*z-F('.10'))**2/(F('1.32')*p-F('.10')*z)),[gain(*map(F,row.split()),s)*10**6//1 for s in map(F,["1.08","1.20","1.30","1.40","1.45","1.50","1.55"])])

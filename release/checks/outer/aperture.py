"""Independent checks for all n=9..47 pressure consumers.
Use gamma and erfc balls, R130 Jensen's full second-order term, and
Sturm variation (not subdivision) for pressure and covariance quartics.
"""
from joins import out8,one,get_rows,digits as F,arb
from knots import A,radius,hazard,ctx
from flint import fmpq_poly as Poly, fmpq
from math import comb,isqrt
from collections import Counter
import re
def rat(q):return fmpq(q.numerator,q.denominator)

def positive(p,l,h):
    # Signed Euclidean remainder chain. Nonzero endpoints required.
    seq=[p,p.derivative()]
    assert p(l)>0 and p(h)>0
    while seq[-1].degree()>0:
        a=-divmod(seq[-2],seq[-1])[1]
        if not a:break
        seq.append(a)
    def v(x):
        signs=[s(x)>0 for s in seq if s(x)]
        return sum(a!=b for a,b in zip(signs,signs[1:]))
    assert v(l)==v(h)

def table(s,k):
    return [line.split() for line in s.splitlines() if re.match('^ +[0-9]',line) and len(line.split())==k]
def md(prefix):return one(out8,'RANK-R'+prefix+'*.md').read_text()
bounds=md('121')
ap={int(n):(F(b),F(r)) for n,b,r in table(bounds,3)}
def radii():
    assert sorted(ap)==list(range(9,48))
    for n,(b,r) in ap.items():
        assert hazard(n,arb(b))<A('1.2804034')
        assert r*r>27 and (n+1)<r*r*F('.08')
        z=Poly([0,1]);y=z*z/rat(r*r);I=1+2*y;B=3-(z-rat(b))**2/(n-1)
        p=rat(b*b)*I*(I-B*y)-y*(1-y)*B**2
        positive(p,rat(b),fmpq(isqrt((n+1)*10**8)+1,10**4))
    print('R121 all 39 pressure floors and circumradius obstructions PASS')

def covariance():
    rows=table(bounds.split('### R123a.')[1],4)
    assert len(rows)==176
    res=[]
    for n,b,y,c in rows:
        n=int(n);d=n-1;b,y,c=map(F,(b,y,c));x=Poly([0,1])
        p=(2+x-n*d*x*x)**2-(3-2*d*x)**2*(x*x+4*x*(1-x)/rat(b*b))
        positive(p,fmpq(0),rat(y))
        f=lambda z:z*z/(1+2*z)
        assert 0<y<1/F(n) and 0<2/(1-d*f(y)-f(1-d*y))<c
        res.append((n,b,c))
    print('R123a 176 eigenvalue and curvature ceilings PASS')
    return res

def upper(n,b,c):
    # Raw Gauss moments on [0,infinity), recurrence stable at high precision.
    d=n-1;r=radius(n,arb(b));q=d/(r*r)
    L=[(A.pi()/2).sqrt()*(r*r/2).exp()*(r/A(2).sqrt()).erfc()]
    L.append(1-r*L[0])
    for j in range(d+1):L.append((j+1)*L[j]-r*L[j+1])
    def power(i,m):return sum(comb(m,j)*L[i+j]/r**j for j in range(m+1))
    I=power(0,d);J=power(2,d-1)/2;X=(power(4,d-2)+r/d*power(3,d-2))/8
    assert I.overlaps(1/hazard(n,arb(b)))
    g=1/A('1.2804034')-I
    a=arb(c)-3+q
    assert J>0 and X>0
    return a>0 and J*a+X*a*a>g

def support():
    # Domain checks only. The signed triangular inequalities are separate.
    ab=md('129-129B').split('### R129b.')
    out=[]
    for name,body,bmin,rmax in [('122',bounds,'.288','48'),('129a',ab[0],'.315','28.6'),
                         ('129b',ab[1],'.307','32.8'),('129c',md('129C'),'.297','39.4'),
                         ('129d',md('129D'),'.320','32.8')]:
        for bp,h,*_ in table(body,17):out.append((name,F(bmin),F(bp),F(h),F(rmax)))
    assert ('129b',F('.307'),F('.335'),F('2.44'),F('32.8')) in out
    assert (F('2.44')-F('.335'))**2/24>F('.17')
    return out

def check():
    radii()
    lower=covariance()
    supp=support()
    consumers=[row for row in get_rows() if row[0]==8]
    types=Counter();support_used=Counter()
    for _,n,a,b,h,c,name in consumers:
        lo,cap=ap[n];a=a or lo
        possible=[t for t,l,r,H,R in supp if l<=a and b<=r and cap<=R and h<=H and (t!='129d' or 21<=n<=25 and b<=F('.335'))]
        assert possible,(n,a,b,h)
        support_used[possible[0]]+=1
        if upper(n,b,c):types['R130']+=1
        else:
            assert any(i==n and L<=a and C<=c for i,L,C in lower),(n,a,b,c,name)
            types['R123a']+=1
    assert sum(types.values())==215
    print('All 215 support joins PASS',dict(support_used))
    print('All 215 curvature ceilings PASS',dict(types))
if __name__=='__main__':check()

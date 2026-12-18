"""Independent outer crossing, aperture and pressure checks. python-flint 0.9.0.
Use the positive chi CDF via Arb's regularized incomplete gamma. No proof
programs are imported. Uniqueness and order of crossings are analytic inputs.
"""
from flint import arb as A, ctx
from fractions import Fraction as F
from pathlib import Path
import re
root=Path(__file__).resolve().parents[3]
ctx.threads=1
ctx.prec=450
if not __debug__: raise RuntimeError("Run with assertions enabled")

def cdf(n,r):return (r*r/2).gamma_lower(A(n)/2,regularized=1)
def density(n,r):return 2*r**(n-1)*(-r*r/2).exp()/(A(2)**(A(n)/2)*(A(n)/2).gamma())
def pressure(n,r):return r-(n-1)/r
def radius(n,b):return (b+(b*b+4*(n-1)).sqrt())/2
def hazard(n,b):
    r=radius(n,b)
    return density(n,r)/(1-cdf(n,r))
def edge(n):return 2/A(n+1).sqrt()
def quant(n,m):
    # Proposal only. Certify it with outward enclosures on both sides.
    x=A(n).sqrt()
    for i in range(11):
        x=(x+(m-cdf(n,x))/density(n,x)).mid()
    e=A("1e-90")
    assert cdf(n,x-e)<m<cdf(n,x+e)
    return A(x,e)
def crossing(k):
    x,y=A(k).sqrt(),A(k+1).sqrt()
    for i in range(12):
        a=cdf(k,x)-cdf(k+1,y)
        f,g=density(k,x),density(k+1,y)
        b,c=pressure(k,x),pressure(k+1,y)
        x,y=((x+(f-g+c*a)/((b-c)*f)).mid(),(y+(f-g+b*a)/((b-c)*g)).mid())
    # At each proposed y endpoint, certify a bracket for the matching
    # x using the CDF and the sign of rho_{k+1}(y) - rho_k(x) on it.
    e,t=A("1e-85"),A("1e-93")
    for s in [-1,1]:
        Y=y+s*e;X=x+s*e
        assert cdf(k,X-t)<cdf(k+1,Y)<cdf(k,X+t)
        assert s*(density(k+1,Y)-density(k,A(X,t)))>0
    x,y=A(x,2*e),A(y,e)
    assert k-1<x*x<k+1 and k<y*y<k+2
    m=cdf(k+1,y);p=density(k+1,y)
    return m,x,y,p
knot={k:crossing(k) for k in range(1,9)}
nmax=[0,4,10,16,22,28,34,40,47]
R0=['','','1.804492794994589507840','2.044179603970080832725097017466','2.266449363199976077080786644676',
    '2.47197185377463640493643421284834430838698477372','2.6632324746840749427116409423039301655560370342176264',
    '2.8425131942320701928118988761091603157514654763730377',
    '3.011659596728689179279355859120997148643030481633119034475603']
for k,(m,x,y,p) in knot.items():
    if k>=2:
        z=R0[k]
        assert 0<(-1 if k==3 else 1)*(y-A(z))<A('1e-'+str(len(z)-2))
        assert m<knot[k-1][0]
    H=p/(1-m); N=nmax[k]+1
    E=hazard(N,edge(N))
    assert H>E
    assert pressure(k,x)>pressure(k+1,y)>0
    if __name__=='__main__':
        print(k,'mass',m.str(23),'lower radius',x.str(20),'higher radius',y.str(20),
              'pressure',pressure(k,x).str(12),pressure(k+1,y).str(12),
              'hazard',H.str(12),'first tail',N,E.str(12),'gap',(H-E).str(10))
def check():
    m,x,y,p=knot[8]; c,_,r,P=knot[7]
    h=A('1.2804034')
    assert p/(1-m)>h and P/c>A('.95723') and p/m<A('.96920')
    assert pressure(8,r)<A('.37991') and pressure(8,x)>A('.362514791')
    assert hazard(48,edge(48))<A('1.279271')
    a=A('.56917072');X=quant(8,a)
    assert a<m<c<a+A('.005124')
    assert A('.362514781')<pressure(8,X)<A('.36251480')
    assert density(8,X)<A('.55163529')
    assert (1+7/r**2)/density(8,X)>3 and (1+7/X**2)/P<A('3.43')
    assert A('.29')*A('3.43')<1 and A('.0021')<A('.29')*(A('.37')-A('.36252'))
    print('Eighth phase anchors including tangent range and common curvature: PASS')
    for b,mass in [('.774','.655'),('.803','.665'),('.831','.67438')]:
        assert cdf(2,radius(2,A(b)))>A(mass)
    assert hazard(4,A('.848'))<A('1.5648')
    assert knot[1][3]/(1-knot[1][0])>A('1.56528')
    for k,first,floors in [(2,4,'.6665 .646 .632 .620 .611 .603 .597'),
            (3,4,'.57659 .556 .542 .5309 .521 .513 .507 .502 .497 .493 .489 .486 .483')]:
        m,_,_,p=knot[k]
        for n,b in enumerate(floors.split(),first):
            assert hazard(n,A(b))<p/(1-m),(n,b)
    print('Slab hazard, disk reuse mass bounds and early contact floors: PASS')
if __name__=='__main__':check()

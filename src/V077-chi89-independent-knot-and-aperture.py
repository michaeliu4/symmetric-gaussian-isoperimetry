"""Directed independent R121/R123 check. Run next to the prospective aperture article."""
from fractions import Fraction as Q
from math import factorial, isqrt, comb,prod
from pathlib import Path
root=Path(__file__).resolve().parent
candidates=['RANK-R121-123-CHI8-PROSPECTIVE-APERTURE.md','chi8-aperture.md']
SRC=next(root.joinpath(p).read_text() for p in candidates if root.joinpath(p).exists())
rows=lambda s:[l.split() for l in s.splitlines() if l[:4]=='    ' and l.strip()[:1].isdigit()]
nrows=rows(SRC.split('### R122.')[0])
assert [int(x[0]) for x in nrows]==list(range(9,48))
table=rows(SRC.split('### R123.')[1].split('### R123a.')[0])
N=360
fac=[factorial(j) for j in range(N+2)]
D=10**126
def atan(q):
    y=Q(1,q);n=112
    t=sum(((-1)**i*y**(2*i+1)/(2*i+1) for i in range(n)),Q(0))
    return t,t+y**(2*n+1)/(2*n+1)
def sqrtbr(x):
    t=x*D*D
    z=isqrt(t.numerator//t.denominator)
    return Q(z,D),Q(z+1,D)
l5,h5=atan(5); l239,h239=atan(239)
pi0,pi1=16*l5-4*h239,16*h5-4*l239
p0=sqrtbr(pi0/2)[0];p1=sqrtbr(pi1/2)[1]
C0=sqrtbr(2/pi1)[0];C1=sqrtbr(2/pi0)[1]
def rhat(d,b):
    def ceilq(a):return -(-a.numerator//a.denominator)
    lo,hi=sqrtbr(b*b+4*d);r=Q(ceilq(10**7*(b+lo)/2),10**7)
    if r*r-b*r-d<0:r+=Q(1,10**7)
    z=r-Q(1,10**7)
    assert r*r-b*r-d>=0 and z*z-b*z-d<0
    return r
def recip_intervals(r,d):
    x=r*r/2
    P=sum(x**j/fac[j] for j in range(N+1));pe=2*x**(N+1)/fac[N+1]
    S=r*sum(((-x)**j/Q((2*j+1)*fac[j]) for j in range(N+1)),Q(0))
    se=r*x**(N+1)/Q((2*N+3)*fac[N+1])
    assert x<N/2 and p0>S
    lo=P*(p0-S);hi=(P+pe)*(p1-S+se)
    J=[(lo,hi),(1-r*hi,1-r*lo)]
    for j in range(d-1):
        a,b=J[j];c,e=J[j+1]
        J.append(((j+1)*a-r*e,(j+1)*b-r*c))
    return J
def reciprocal(r,d):
    J=recip_intervals(r,d)
    return [sum(comb(d,i)*J[i][k]/r**i for i in range(d+1)) for k in (0,1)]
haz=Q('1.2804034')
mm=Q(1)
for n,b,L in nrows:
    n=int(n);r=rhat(n-1,Q(b));a,z=reciprocal(r,n-1)
    gap=a-1/haz
    assert gap>Q('0.000000049'),(n,float(gap))
    mm=min(gap,mm)
cap_hi=1/reciprocal(Q(7),47)[0]
assert cap_hi<Q('1.279271')
print(39,'pressure floors, min reciprocal slack',float(mm),'rank 48 cap',float(cap_hi),flush=True)
G=list(map(Q,['1','14/3','25/3','184/27','2.2']))
den=[Q(1),Q(4,3),Q(4,9)]
assert all(comb(6,i)>=sum(G[j]*den[i-j] for j in range(5) if 0<=i-j<3) for i in range(7))
mind=Q(1);mink=Q(1);count=0
for n,*columns in table[:1]:
    d=int(n)-1
    assert len(columns)==10
    for k,C in enumerate(columns):
        if C=='-':continue
        r=rhat(d,Q(29+k,100));J=recip_intervals(r,d)
        L,H=[sum(comb(d,i)*J[i][j]/r**i for i in range(d+1)) for j in (0,1)]
        K=sum(comb(d-6,i)*g*J[i+j+2][0]/(2*r**(i+j)) for i in range(d-5) for j,g in enumerate(G))
        assert K>Q('.12106') and 1/haz>H,(n,k,float(K),float(1/haz-H))
        gap=Q(C)-(3-Q(d)/r**2+(1/haz-L)/Q('.120'))
        assert gap>Q('.000004'),(n,k,float(gap))
        mind=min(mind,gap);mink=min(mink,K);count+=1
assert count==3
print(count,'curvature caps; min integral',float(mink),'min strict margin',float(mind),flush=True)
def series(x,j):
    N=140
    a=sum(((-x)**i/(fac[i]*(j+2*i if j else 1)) for i in range(N+1)),Q(0))
    return a-x**(N+1)/(fac[N+1]*(j+2*N+2 if j else 1)),a
def stats(n,r):
    c=Q(1,prod(range(n-2,0,-2)))
    l,h=(C0*c,C1*c) if n%2 else (c,c)
    m0,m1=series(r*r/2,n);g0,g1=series(r*r/2,0)
    return (m0*l*r**n,m1*h*r**n),(g0*l*r**(n-1),g1*h*r**(n-1))
R=Q('3.011659596728689179279355859120997148643030481633119034475603')
R8=Q('2.8332103077355073351686317150410117325178939791436433200279551939346776226')
eps=Q(1,10**60);e2=Q(1,10**66)
anchor=Q('.5691707222185276413118728935851370106729996655255982202569347778396858867')
for i in (0,1):
    m,p=stats(9,R+i*eps)
    l,pl=stats(8,R8+i*eps-e2);h,ph=stats(8,R8+i*eps+e2)
    gap=min(m[0]-l[1], h[0]-m[1])
    assert gap>Q('5.51e-67'),float(gap)
    lo=p[0]-pl[1];hi=p[1]-ph[0]
    assert (Q('-3.374e-63')<lo<hi<Q('-3.372e-63') if i==0 else Q('5.97e-64')<lo<hi<Q('5.98e-64'))
    print('8/9 knot',i,'CDF min distance',float(gap),'density gap',float(lo),float(hi),flush=True)
# Anchor for the directed Taylor signs has its own narrow bracket; the radius
# interval above suffices for the weaker reference transfer in V77 §3.
print('directed rank-9 stationary radius bracket verified')

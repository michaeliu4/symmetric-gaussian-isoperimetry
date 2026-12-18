"""Independent exact interval checks for the ten-dimensional tie. Standard library, no writes."""
from fractions import Fraction as Q
from math import isqrt
if not __debug__: raise RuntimeError("Assertions required")
def nums(s):return tuple(map(Q,s.split()))
def atan(n,d):return sum(Q((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(n))
pi0=16*atan(28,5)-4*atan(29,239)
pi1=16*atan(29,5)-4*atan(28,239)
unit=10**32
c0=Q(isqrt((2*unit**2/pi1).__floor__()),unit)
c1=Q(1+isqrt((2*unit**2/pi0).__floor__()),unit)
def chi(n,r):
    l,u=(c0/105,c1/105) if n==9 else (Q(1,384),)*2
    def pos(h):
        term=z=Q(1)
        for i in range(1,65):
            term*=r*r/(h+2*i); z+=term
        rate=r*r/(h+130)
        assert 0<rate<1
        return z,z+term*rate/(1-rate)
    e0,e1=pos(0);w0,w1=pos(n)
    a,b=l*r**(n-1)/e1,u*r**(n-1)/e0
    return a,b,a*w0*r/n,b*w1*r/n
for index,row in enumerate([
    '.5649667138 3.00404876562616 3.00404876562617 3.17213332935559 3.17213332935560',
    '.5649667141 3.00404876616856 3.00404876616857 3.17213332989799 3.17213332989800']):
    t,q,r,y,z=nums(row)
    a,b,c,d=chi(9,q),chi(9,r),chi(10,y),chi(10,z)
    assert q*q>8 and y*y>9
    assert max(a[3],c[3])<t<min(b[2],d[2])
    if index==0:assert b[0]>c[1]
    else:assert d[0]>a[1]
    assert Q('.56496671')<t<Q('.56496672')
    assert Q('3.17213')<y<z<Q('3.17214')
    assert Q('.3332')<Q('.33492597')<y-9/y<z-9/z<q-8/q<r-8/r<Q('.34097617')<Q('.341')
    assert Q('.55309889')<d[0]<c[1]<Q('.55309891')
lo,hi,m,M=nums('.55309889 .55309891 .5649667138 .5649667141')
assert Q('.978')<lo/M<hi/m<Q('.9791')
assert lo/(1-m)>Q('1.2701')
assert hi<Q('.553099')
print("PASS nine/ten crossing, P/m, P/(1-m), pressure, and radius intervals")
for k,b,n in zip(range(9,14),nums('.33492 .31766 .30281 .28985 .27842'),[34,38,42,46,50]):
    assert (n+1)*b*b<4<(n+2)*b*b
assert Q('.27842')>Q('.267')
assert Q('.281')**2*51>4 and Q('.283')**2*50>4
for n,y,delta in [(50,Q('.557'),Q('.370')),(49,Q('.566'),Q('.360'))]:
    assert Q('.95840')-y>delta
print('PASS ranks nine to thirteen trace cutoffs and R188/R189 terminal pressure ranges')

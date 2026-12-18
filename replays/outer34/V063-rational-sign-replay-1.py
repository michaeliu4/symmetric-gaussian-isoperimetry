if not __debug__: raise RuntimeError("Assertions required.")
from fractions import Fraction as Fr
from math import factorial,isqrt

def q0(a):
    return Fr(str(a))

def atan(n):
    return sum(Fr((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(35))
p0=16*atan(5)-4*atan(239)
p1=p0-Fr(1,10**44)
p2=p0+Fr(1,10**44)
def sq(x):
    y=isqrt((10**110*x.numerator)//x.denominator)
    return Fr(y,10**55),Fr(y+1,10**55)
c0,c1=sq(2/p2)[0],sq(2/p1)[1]
def chi(n,x,N=240):
    z=-x*x/2
    terms=[Fr(1)]
    for k in range(1,N+2):
        terms.append(terms[-1]*z/k)
    out=[]
    for j,c in ((N+1,c0),(N,c1)):
        rho=c*x**(n-1)*sum(terms[:j+1])/(n-2)
        F=c*x**n*sum(t/(n+2*i) for i,t in enumerate(terms[:j+1]))/(n-2)
        out.append((rho,F))
    return out
seeds=["3599397767545870130038 4505840486472197674","295456560795867145040 8909358420502276387","8922015050992356785 9931559260775795690","99114634315619847 9998606662088143738","405058856654886 9999990501891001375","608981360558 9999999977807482225","336818072 9999999999981934109","68532 9999999999999994817","5 9999999999999999999"]
for y,pair in enumerate(seeds,2):
    x=Fr(y)
    a0,F0=map(int,pair.split())
    for rho,F in chi(5,x):
        assert abs(rho*10**23/x**4-a0)<1
        assert abs(F*10**19-F0)<1
for a,p,d,lo,hi in [('.6176348','.5286163','.60627','1.74947728','1.74947730'),('.622','.52593986','.61994','1.757755971','1.757755973')]:
    a,p,d,lo,hi=map(q0,[a,p,d,lo,hi])
    pl,fl=chi(3,lo,70)[1]
    ph,fh=chi(3,hi,70)[0]
    assert fl<a<fh and pl<p and lo-2/lo>d
    if a==q0('.622'):assert hi-2/hi<q0('.620')
    else:assert ph/(1-a)>q0('1.38248')
b=q0('.5567')
lo,hi=[(b+t)/2 for t in sq(b*b+16)]
pl=chi(5,lo,70)[1][0]
fh=chi(5,hi,70)[1][1]
assert pl/(1-fh)<q0('1.38246')
print("seeds, two anchors, and lower hazard PASS")

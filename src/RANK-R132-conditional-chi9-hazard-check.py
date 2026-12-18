# R132. Pure rational arithmetic, all decimals exact.
from fractions import Fraction as Q
from math import isqrt
def arc(x,n=120):
    A=sum(Q((-1)**k,(2*k+1)*x**(2*k+1)) for k in range(n))
    return A,A+Q(1,(2*n+1)*x**(2*n+1))
u,v=arc(5); l,h=arc(239)
pl,ph=16*u-4*h,16*v-4*l
S=10**140
def sr(q):
    z=isqrt(q.numerator*S**2//q.denominator)
    return Q(z,S),Q(z+1,S)
al=sr(2/ph)[0];ah=sr(2/pl)[1]
def bounds(n,r):
    """F lower/upper and rho lower/upper."""
    assert 0<r<8
    a,b=(al,ah) if n%2 else (Q(1),Q(1))
    for k in range(1 if n%2 else 2,n,2):a/=k;b/=k
    t=r*r/2; x,y=t.numerator,t.denominator
    L=H=S;fl=fh=dl=dh=0
    # At each k, L,H bound S*t^k/k! in integers.
    for k in range(261):
        v=n+2*k
        if k%2:
            fl-= -(-H//v);fh-=L//v; dl-=H;dh-=L
        else:
            if k<260: fl+=L//v;dl+=L
            fh+= -(-H//v);dh+=H
        L,H=L*x//((k+1)*y), -(-H*x//((k+1)*y))
    assert fl>0 and dl>0
    return a*(r**n)*fl/S,b*(r**n)*fh/S,a*(r**(n-1))*dl/S,b*(r**(n-1))*dh/S
R=Q('3.172133329552519447744005107223852035369477214469347502255162'); r=Q('3.0040487658230867263934372048857635630482184932039502913011563208155766')
H=Q('1.271394429')
for i in (0,1):
    y=R+Q(i,10**60); xx=r+Q(i,10**60)
    f,F,g,G=bounds(10,y)
    assert Q('.56496671390891842010')<f<F<Q('.56496671390891842011')
    assert Q('.55309889637568567611')<g<G<Q('.55309889637568567612')
    assert g/(1-f)>H and G/f<Q('.978994')
    assert Q('.33492597885468')<y-9/y<Q('.33492597885469')
    for j in (-1,1):
        x=xx+Q(j,10**66);a,A,b,B=bounds(9,x)
        assert Q('.34097615161801')<x-8/x<Q('.34097615161802')
        assert Q(5,10**67)<(f-A if j==-1 else a-F)
        assert (G-b < -Q(2,10**63)) if i==0 else (g-B>Q(1,10**63))
        print(i,j,float(f-A),float(g-B))
# R_n(b0) enclosed upward. Monotone exterior hazard.
floors=[Q(i,10**5) for i in [33492,32972,32518,32117,31760,31439,31148,30883,30640,30417,30210,30018,29839,29671,29514,29366,29227,29096,28971,28853,28740,28634,28532,28434,28341,28252,28166,28084,28005,27930,27856,27786,27718,27652,27589,27528,27468,27411,27355,27301,27249,27198,27149,27100]]
assert len(floors)==44
margin=Q(1)
for n,c in enumerate(floors,10):
    r=(c+sr(c*c+4*(n-1))[1])/2
    f,F,g,G=bounds(n,r)
    assert F<1 and G/(1-F)<H
    margin=min(margin,H-G/(1-F))
    print(n,float(c),float(2+2*sr(Q(n-1))[1]/c))
print("min hazard margin",float(margin))
assert margin>Q(7,10**8)
f,F,g,G=bounds(54,sr(Q(55))[1])
assert F<1 and G/(1-F)<Q('1.270836')

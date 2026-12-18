"""Exact independent check of the R115 retained-hazard price."""
from fractions import Fraction as Q
from math import factorial, isqrt, comb
N=220
fac=[factorial(j) for j in range(N+2)]
D=10**22
p0=Q('.'+'253314137315500251207882642405522626503493370304969158314961788171146827303920987473297919')+1
p1=p0+Q(1,10**90)
def atan(q):
    y=Q(1,q)
    s=sum(((-1)**i*y**(2*i+1)/(2*i+1) for i in range(80)),Q(0))
    return s,s+y**161/161
l5,h5=atan(5); l239,h239=atan(239)
assert 2*p0*p0<16*l5-4*h239<16*h5-4*l239<2*p1*p1
def ceilq(a):
    return -(-a.numerator//a.denominator)
def rhat(d,b):
    x=D**2*(b*b+4*d)
    z=isqrt(x.numerator//x.denominator)
    lo=(b+Q(z,D))/2; hi=(b+Q(z+1,D))/2
    assert ceilq(10**7*lo)==ceilq(10**7*hi)
    return Q(ceilq(10**7*hi),10**7)
def recip_intervals(r,d):
    x=r*r/2
    P=sum(x**j/fac[j] for j in range(N+1))
    pe=2*x**(N+1)/fac[N+1]
    S=r*sum(((-x)**j/Q((2*j+1)*fac[j]) for j in range(N+1)),Q(0))
    se=r*x**(N+1)/Q((2*N+3)*fac[N+1])
    l=P*(p0-S);h=(P+pe)*(p1-S+se)
    J=[(l,h),(1-r*h,1-r*l)]
    for j in range(d-1):
        a,b=J[j];c,e=J[j+1]
        J.append(((j+1)*a-r*e,(j+1)*b-r*c))
    return J
G=list(map(Q,["1","14/3","25/3","184/27","2.2"]))
den=[Q(1),Q(4,3),Q(4,9)]
assert all(comb(6,i)>=sum(G[j]*den[i-j] for j in range(5) if 0<=i-j<3) for i in range(7))
mind=Q(1); mink=Q(1); count=0
for n,*columns in [["7","-","-","-","-","-","2.191","2.228","2.265","2.301"],["8","-","-","-","-","2.173","2.210","2.247","2.283","2.320"],["9","-","-","-","2.152","2.189","2.226","2.262","2.299","2.335"],["10","-","-","2.129","2.166","2.203","2.239","2.276","2.312","2.348"],["11","-","-","2.141","2.178","2.215","2.251","2.287","2.323","2.359"],["12","-","2.115","2.152","2.189","2.225","2.261","2.297","2.333","2.368"],["13","-","2.125","2.162","2.198","2.235","2.271","2.306","2.342","2.377"],["14","-","2.134","2.170","2.207","2.243","2.279","2.314","2.350","2.385"],["15","2.105","2.142","2.178","2.214","2.250","2.286","2.322","2.357","2.392"],["16","2.112","2.149","2.185","2.221","2.257","2.293","2.328","2.363","2.398"]]:
    d=int(n)-1
    for k,C in enumerate(columns):
        if C=='-':continue
        r=rhat(d,Q(37+k,100))
        J=recip_intervals(r,d)
        L=sum(comb(d,i)*J[i][0]/r**i for i in range(d+1))
        K=sum(comb(d-6,i)*g*J[i+j+2][0]/(2*r**(i+j)) for i in range(d-5) for j,g in enumerate(G))
        assert K>Q('.109'),(n,k,float(K))
        bound=3-Q(d)/r**2+(1/Q('1.305')-L)/Q('.109')
        gap=Q(C)-bound
        assert gap>Q(1,10**6), (n,k,float(bound),C)
        mind=min(mind,gap);mink=min(mink,K);count+=1
print(count,'retained-hazard entries; min integral',float(mink),'min normalized margin',float(mind))

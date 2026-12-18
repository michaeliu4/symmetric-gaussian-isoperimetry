# Exact rational power summaries for G310. Python 3, no external packages.
from fractions import Fraction as F
from math import comb
from itertools import product
def poly(z,i,v,l):
    d=F('.36'); q=F('.16'); tau=F('.20'); m1=F('.17'); D=z*z; j=F('.31'); g=F('.492'); b=F('.22'); B=b*b
    r=F('.05') if i%2 else (F('.434')*D+F('.64')*D*D if i<2 else F('.446')*D+F('.665')*D*D)
    V=F('.112')+F('.25')*r+F('.211')*D; N1=F('.111')+F('.48')*r+F('.254')*v; W=F('.063')+F('.82')*r+F('.40')*D
    k=F('.629')-F('1.546')*l+F('.060')*D+F('.053')*z-F('.229')*r
    gamma=g+r-F('.0729872')*k+v
    N=g*g*B+F('.104')*r+F('.055')*v+F('.015')*B*k
    w=B*(F('.508')+F('.163')*D)*(gamma-l)
    s=F('.25')-gamma/2+N+2*w-l*B*(F('.6045')-F('.5')*D)+z*(F('.01293')+F('.03080')*r+F('.00495')*D-F('.019')*(F('.31')-l))
    if i>=2:
        d=F('.75'); q=F('.24'); tau=F('.105'); m1=F('.048')
        V=F('.112')+F('.15')*D; N1=F('.109')+F('.40')*r; W=F('.052')+F('.60')*r+F('.22')*D
        k=F('.454')-F('1.01')*l+F('.035')*D+F('.036')*z-F('.06')*r
        gamma=g+r-F('.0729872')*k
        N=g*g*B+F('.087')*r-F('.007')*B*k
        w=B*(F('.508')+F('.115')*D)*(gamma-l)
        s=F('.25')-gamma/2+N+2*w-l*B*(F('.6045')-F('.5')*D)+z*(F('.008')+F('.032')*r+F('.004')*D)
    t=2*d+q; o=d+q; m=F('.513')+F('.30')*D; m0=1+t*B-m1
    inf=(m0+(F('.36') if i<2 else F('.22')))*(V+F('.137')*D)+F('.44')*t*V*V
    a1=(1+tau)*(F('1.05') if i<2 else F('1.034')); a2=(1+1/tau)*F('.25')
    S0=s-m1*(gamma-2*l)-m1*t*N+F('.5')*m1*m1*gamma-2*d*w+q*(N-B*gamma/2)+F('.5')*t*t*B*V*V*(gamma-l)+F('.5')*(d*d+o*o)*W*W
    ca=a1*(-o*(1-m1)+F('.5')*t*t*(B+D)+(F('.046') if i<2 else F('.034'))*o*o-(F('.031') if i<2 else F('.035'))*t*o)+a2*(m0*m0*m-2*q*m0)
    cb=a1*(q*b*F('.087')/2+t*t*F('.087')*V+b*t*o*V*N1)+a2*(F('.72')*F('.087')*inf*m0+F('.44')*t*(m0*m-q)*V*N1)
    cc=a2*((b*t*V*N1)**2*m+F('.72')*F('.087')*inf*(b*t*V*N1))
    es=a1*S0+a2*q*q*W*W+cc
    T=320*(F('.5')*es+j*j/32+(2+j)**2*(l*F('.5')*B)/32-j/8*(gamma-F('.5')-2*s+B*l))
    L=F('6.455')-F('42.45')*r+F('4.43')*D if i<2 else F('6.52')-F('42.45')*r+F('4.83')*D
    return -ca*(L-T)-40*cb**2
def check(i,dr,l):
    n=22; a=[poly(F(26*k,100*n),i,dr,l) for k in range(n+2)]
    powers=[F(0)]*(n+1); base=[F(1)]
    for j in range(n+1):
        for k,v in enumerate(base): powers[k]+=a[0]*v
        base=[(n*(base[k-1] if k else 0)-j*(base[k] if k<=j else 0))/F(j+1) for k in range(j+2)]
        a=[y-x for x,y in zip(a,a[1:])]
    assert not a[0]
    print('r-upper',i,'lambda',l)
    print(*(round(float(p),8) for p in powers[:11]))
    print('absolute tail',float(sum(map(abs,powers[11:]))))
for i in range(4):
    for l in ([0,F('.16')] if i<2 else [F('.16'),F('.306')]):
        check(i,0,l)
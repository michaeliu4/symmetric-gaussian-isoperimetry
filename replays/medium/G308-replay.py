# Exact rational power summaries for G308. Python 3, no external packages.
from fractions import Fraction as F
from math import comb
from itertools import product
def poly(z,i,v,l):
    d=F('.68'); q=F('.235'); tau=F('.12'); m1=F('.0525'); D=z*z; j=F('.31'); g=F('.494'); b=F('.20'); B=F('.04')
    r=F('.147') if i else F('.444')*D+F('.65')*D*D
    V=F('.104')+F('.45')*r+F('.21')*D; N1=F('.108')+F('.42')*r+F('.27')*v; W=F('.064')+F('.56')*r+F('.20')*D
    k=F('.61')-F('1.48')*l+F('.043')*D+F('.051')*z
    gamma=g+r-F('.06024')*k+v
    N=g*g*B+F('.090')*r+F('.053')*v+F('.030')*B*k
    w=B*(F('.506')+F('.15')*D)*(gamma-l)
    s=F('.25')-gamma/2+N+2*w-l*B*(F('.607')-F('.5')*D)+F('.001')+F('.012')*z+F('.020')*r
    t=2*d+q; o=d+q; m=F('.513')+F('.29')*D; m0=1+t*B-m1
    inf=(m0+F('.30'))*(V+F('.123')*D)+F('.4')*t*V*V
    a1=(1+tau)*F('1.04'); a2=(1+1/tau)*F('.25')
    S0=s-m1*(gamma-2*l)-m1*t*N+F('.5')*m1*m1*gamma-2*d*w+q*(N-B*gamma/2)+F('.5')*t*t*B*V*V*(gamma-l)+F('.5')*(d*d+o*o)*W*W
    ca=a1*(-o*(1-m1)+F('.5')*t*t*(B+D)+F('.040')*o*o)+a2*(m0*m0*m-2*q*m0)
    cb=a1*(q*b*F('.079')/2+t*t*F('.079')*V+b*t*o*V*N1)+a2*(F('.72')*F('.079')*inf*m0+F('.4')*t*(m0*m-q)*V*N1)
    cc=a2*((b*t*V*N1)**2*m+F('.72')*F('.079')*inf*(b*t*V*N1))
    es=a1*S0+a2*q*q*W*W+cc
    T=320*(F('.5')*es+j*j/32+(2+j)**2*(l*F('.5')*B)/32-j/8*(gamma-F('.5')-2*s+B*l))
    L=F('6.51')-F('42.54')*r+5*D
    return -ca*(L-T)-40*cb**2
def check(i,dr,l):
    n=20; a=[poly(F(49*k,100*n),i,dr,l) for k in range(n+2)]
    powers=[F(0)]*(n+1); base=[F(1)]
    for j in range(n+1):
        for k,v in enumerate(base): powers[k]+=a[0]*v
        base=[(n*(base[k-1] if k else 0)-j*(base[k] if k<=j else 0))/F(j+1) for k in range(j+2)]
        a=[y-x for x,y in zip(a,a[1:])]
    assert not a[0]
    print('r-upper',i,'lambda',l)
    print(*(round(float(p),8) for p in powers[:11]))
    print('absolute tail',float(sum(map(abs,powers[11:]))))
for i,l in product([0,1],[0,F('.31')]):
    check(i,0,l)

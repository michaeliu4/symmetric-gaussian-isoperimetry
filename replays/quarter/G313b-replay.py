# Optional exact power expansion for G313b. No external packages.
from fractions import Fraction as F
def poly(z,i,dr,l):
    D=z*z;b=F('.25');B=F('.0625');j=F('.31');d=F('1.08');q=F('.39');tau=F('.1');m1=F('.061');g=F('.49')
    r=F('.072') if i else F('.433')*D+F('.63')*D*D
    V=F('.128')+F('.17')*D;k=F('.485')-F('1.075')*l+F('.050')*z+F('.070')*D+F('.055')*r
    extra=z*(F('.0114')+F('.0334')*r+F('.00508')*z)+F('.00352')*D
    L=F('6.54')-43*r+F('4.09')*D;theta=F('1.82');Rc=F('.0022')
    t=2*d+q;o=d+q;m=F('.517')+F('.30')*D;m0=1+t*F('.0625')-m1;n0=F('.099')
    a1=(1+tau)*F('1.044');a2=(1+1/tau)*F('.25');C=a1+F('.155')
    Nstar=F('.01504')+F('.114')*r;omega=F('.5')*(F('.140')+F('1.2')*r+F('.17')*D)
    RG=F('1.733')*z*Nstar+F('.099')*V*V+F('.001')*D
    R=b*t*RG;xi=F('.61');cp=F('1.30');gs=F('.38');T0=Rc+theta*F('.25')*omega**2
    R0=k+F('.49')+r-l+F('.001')-F('.235')
    Mis=T0*(R0+F('.022')**2*D/F('.0484'))+(3*xi**2*Nstar**2*D+cp**2*omega**4*F('.099')**2)/(4*Rc)+F('.226')*z*Nstar
    inf=m0*(V+F('.141')*D)+b*t*(V*V+F('.003')*D);vinf=b*o*F('1.22')*z
    ca=a1*(-o*(1-m1)+F('.5')*t*t*(F('.0625')+D)+F('.043')*o*o-F('.042')*t*o)+a2*(m0*m0*m-2*q*m0+F('.66')*n0*vinf*m0)+C*(gs+T0/F('.0484'))
    cb=a1*(q*b*n0/2+t*t*n0*V+b*t*o*RG)+a2*(F('.66')*n0*(inf*m0+vinf*R)+2*(m0*m-q)*R)+C*T0*F('.044')*z/F('.0484')
    cc=a2*(R**2*m+F('.66')*n0*inf*R+(2*q*m0-m0*m0*F('.517'))*F('.0198')*D)
    gamma=F('.49')+r-F('1.51')*B*k;N=g*g*B+F('.114')*r-F('.008')*B*k;w=B*(F('.51')+F('.10')*D)*(gamma-l)
    s=F('.25')-gamma/2+(1-gs)*N+2*w-l*B*(F('.60')-F('.5')*D)+extra+Mis
    S0=s-m1*(gamma-2*l)-m1*t*N+F('.5')*m1*m1*gamma-d*2*w+q*(N-B*gamma/2)+F('.5')*t*t*B*V*V*(gamma-l)
    es=a1*S0+cc
    T=320*(F('.5')*es+j*j/32+(2+j)**2*(l*F('.5')*B)/32-j/8*(gamma-F('.5')-2*s+B*l))
    return -ca*(L-T)-40*cb**2
def check(i,dr,l):
    n=26; a=[poly(F(26*k,100*n),i,dr,l) for k in range(n+2)]
    powers=[F(0)]*(n+1); base=[F(1)]
    for j in range(n+1):
        for k,v in enumerate(base): powers[k]+=a[0]*v
        base=[(n*(base[k-1] if k else 0)-j*(base[k] if k<=j else 0))/F(j+1) for k in range(j+2)]
        a=[y-x for x,y in zip(a,a[1:])]
    assert not a[0]
    print('r-upper',i,'lambda',l)
    print(*(round(float(p),8) for p in powers[:11]))
    print('absolute tail',float(sum(map(abs,powers[11:]))))
for i in (0,1):
    for l in (F('.16'),F('.31')):
        check(i,0,l)
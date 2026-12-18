# Optional G314 power expansion, standard library rational arithmetic only.
from fractions import Fraction as F
def poly(z,i,dr,l):
    D=z*z;b=F('.25');B=F('.0625');j=F('.31');g=F('.49');n=F('.099')
    if i:
        r=F('.10')*dr;d=F('.50');q=F('.17');p=F('.0713');tau=F('.175');delta=F('.69')
        a1=F('1.050')*(1+tau); yo=F('.050'); tod=F('.041')
        V=F('.128')+F('.243')*D;W=F('.072')+F('.63')*r+F('.25')*D
        n1=F('.123125');n2=F('.00183');n3=F('.01507')
        ep=z*(F('.01284')+F('.034')*r+F('.00525')*z)
        k=F('.4831')-F('1.077')*l+F('.024')*D+F('.050')*z+F('.067')*r
        budget=F('9.30')+19*D-86*r
    else:
        r=F('.164')*dr;d=F('.28');q=F('.11');p=F('.08');tau=F('.35');delta=F('.75')
        a1=F('1.058')*(1+tau);yo=F('.058');tod=F('.037')
        V=F('.183');W=F('.080')+F('.75')*r+F('.31')*D
        n1=F('.131375');n2=F('.0155');n3=F('.01546')
        ep=z*(F('.01788')+F('.0461')*r+F('.00724')*D)
        k=F('.565')-F('1.319')*l+F('.032')*D+F('.061')*z+F('.035')*r
        budget=12+16*D-97*r
    t=2*d+q;o=d+q;m=F('.517')+F('.31')*D;m0=1+t*B-p;a2=(1+1/tau)*F('.25')
    H=F('1.733')*z*(n3+n1*r+F('.003')*D)+n*V*V+F('.004')*D
    U=b*t*H;I0=m0*(V+F('.153')*D)+b*t*(V*V+F('.004')*D);I1=b*o*F('1.50')*z
    ca=a1*(-o*(1-p)+F('.5')*t*t*(B+D)+yo*o*o-tod*t*o)+a2*(m0*m0*m-2*q*m0+delta*n*I1*m0)
    cb=a1*(q*b*n/2+t*t*n*V+b*t*o*H)+a2*(delta*n*(I0*m0+I1*U)+2*(m0*m-q)*U)
    cc=a2*(U**2*m+delta*n*I0*U)
    gamma=g+r-F('1.51')*B*k;N=g*g*B+n1*r+n2*B*k;w=B*(F('.51')-F('.125')*D)*(gamma-l)
    s=F('.25')-gamma/2+N+2*w-l*B*(F('.60')-F('.4135')*D)+ep
    S0=s-p*(gamma-2*l)-p*t*N+F('.5')*p*p*gamma-d*2*w+q*(N-B*gamma/2)+F('.5')*t*t*B*V*V*(gamma-l)+F('.5')*(d*d+o*o)*W*W
    es=a1*S0+a2*q*q*W*W+cc
    T=320*(F('.5')*es+j*j/32+(2+j)**2*l*B/64-j/8*(gamma-F('.5')-2*s+B*l))
    return -ca*(budget-T)-40*cb**2
def check(i,dr,l):
    n=14; a=[poly(F((347 if i else 490)*k,1000*n),i,dr,l) for k in range(n+2)]
    powers=[F(0)]*(n+1); base=[F(1)]
    for j in range(n+1):
        for k,v in enumerate(base): powers[k]+=a[0]*v
        base=[(n*(base[k-1] if k else 0)-j*(base[k] if k<=j else 0))/F(j+1) for k in range(j+2)]
        a=[y-x for x,y in zip(a,a[1:])]
    assert not a[0]
    print('small',i,'r-upper',dr,'lambda',l)
    print(*(round(float(p),8) for p in powers[:11]))
    print('absolute tail',float(sum(map(abs,powers[11:]))))
for i in (0,1):
    for dr in (0,1):
        for l in (F('.085'),F('.31')):
            check(i,dr,l)
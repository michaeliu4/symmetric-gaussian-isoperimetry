"""Independent exact coefficient/sign checks from G313b, G314 and R273/275/275a prose.

No archived script is imported. Rational decimals are exact. This verifies
scalar implications only; analytic inequalities feeding them remain premises.
"""
import sympy as s
from math import comb
Q=s.Rational
z,R,l,h=s.symbols('z R l h', real=True)
D=z*z
def q(x): return Q(str(x))
def coeffs(p,v):
    p=s.Poly(s.expand(p),v)
    return [p.nth(i) for i in range(p.degree()+1)]
def bern(p,v,a,b,n=None):
    x=s.Symbol('x'); c=coeffs(p.subs(v,a+(b-a)*x),x)
    n=max(n or 0,len(c)-1)
    return [sum(c[j]*Q(comb(i,j),comb(n,j)) for j in range(min(i,len(c)-1)+1)) for i in range(n+1)]
def terminal(small,row=0):
    B=q('.0625');b=q('.25');g=q('.49');j=q('.31');n=q('.099')
    if small:
        a1=q('1.10')*q('1.044');a2=q('2.75');C=a1+j/2
        d=q('1.08');qq=q('.39');p=q('.061');t=2*d+qq;o=d+qq
        V=q('.128')+q('.17')*D; W=None; m=q('.517')+q('.30')*D
        m0=1-p+t*B; km=q('.485')-q('1.075')*l+q('.050')*z+q('.070')*D+q('.055')*R
        Ns=q('.01504')+q('.114')*R; omega=(q('.140')+q('1.2')*R+q('.17')*D)/2
        T0=q('.0022')+q('1.82')*b*omega**2
        Ex=T0*(km+g+R-l+q('.001')-q('.235')+q('.022')**2*D/q('.0484'))
        Ex+=(3*q('.61')**2*Ns**2*D+q('1.30')**2*omega**4*n**2)/(4*q('.0022'))+q('.226')*z*Ns
        H=q('1.733')*z*Ns+n*V**2+q('.001')*D
        I0=m0*(V+q('.141')*D)+b*t*(V**2+q('.003')*D);I1=b*o*q('1.22')*z
        delta=q('.66');u=q('.043');ii=q('.042')
        err=z*(q('.0114')+q('.0334')*R+q('.00508')*z)+q('.00352')*D+Ex
        N=g*g*B+q('.114')*R-q('.008')*B*km
        wfactor=q('.51')+q('.10')*D
        lamfactor=q('.60')-q('.50')*D
        L=q('6.54')-43*R+q('4.09')*D
    else:
        if row==1:
            d=q('.50');qq=q('.17');p=q('.0713');tau=q('.175');delta=q('.69')
            a1=(1+tau)*q('1.050');u=q('.050');ii=q('.041')
            V=q('.128')+q('.243')*D;W=q('.072')+q('.63')*R+q('.25')*D
            n1=q('.123125');n2=q('.00183');n3=q('.01507')
            err=z*(q('.01284')+q('.034')*R+q('.00525')*z)
            km=q('.4831')-q('1.077')*l+q('.024')*D+q('.050')*z+q('.067')*R
            L=q('9.30')+19*D-86*R
        else:
            d=q('.28');qq=q('.11');p=q('.08');tau=q('.35');delta=q('.75')
            a1=(1+tau)*q('1.058');u=q('.058');ii=q('.037')
            V=q('.183');W=q('.080')+q('.75')*R+q('.31')*D
            n1=q('.131375');n2=q('.0155');n3=q('.01546')
            err=z*(q('.01788')+q('.0461')*R+q('.00724')*D)
            km=q('.565')-q('1.319')*l+q('.032')*D+q('.061')*z+q('.035')*R
            L=12+16*D-97*R
        a2=(1+1/tau)/4;C=a1+j/2;t=2*d+qq;o=d+qq
        m=q('.517')+q('.31')*D;m0=1-p+t*B
        H=q('1.733')*z*(n3+n1*R+q('.003')*D)+n*V**2+q('.004')*D
        I0=m0*(V+q('.153')*D)+b*t*(V**2+q('.004')*D);I1=q('1.50')*b*o*z
        N=g*g*B+n1*R+n2*B*km
        wfactor=q('.51')-q('.125')*D;lamfactor=q('.60')-q('.4135')*D
    U=b*t*H
    ca=a1*(-o*(1-p)+t*t*(B+D)/2+u*o*o-ii*t*o)+a2*(m*m0*m0-2*qq*m0+delta*n*I1*m0)
    cb=a1*(qq*b*n/2+t*t*n*V+b*t*o*H)+a2*(delta*n*(I0*m0+I1*U)+2*(m*m0-qq)*U)
    cc=a2*(m*U*U+delta*n*I0*U)
    if small:
        ca+=C*(q('.38')+T0/q('.0484'))
        cb+=C*T0*q('.044')*z/q('.0484')
        cc+=a2*(2*qq*m0-q('.517')*m0*m0)*q('.0198')*D
    gamma=g+R-q('1.51')*B*km;w=B*wfactor*(gamma-l)
    slack=q('.25')-gamma/2+(q('.62') if small else 1)*N+2*w-B*lamfactor*l+err
    S0=slack-p*(gamma-2*l)-p*t*N+p*p*gamma/2-2*d*w+qq*(N-B*gamma/2)+t*t*B*V*V*(gamma-l)/2
    Es=a1*S0+cc
    if not small: Es+=(a1*(d*d+o*o)/2+a2*qq*qq)*W*W
    Tot=320*(Es/2+j*j/32+(2+j)**2*B*l/64-j*(gamma-q('.5')-2*slack+B*l)/8)
    P=(-ca)*(L-Tot)-40*cb*cb
    return P,ca,Tot+40*cb*cb/(-ca)-L

def check_terminals():
    x=s.Symbol('x')
    P,ca,E=terminal(True)
    assert s.diff(P,l,2)==0
    for rface in (q('.433')*D+q('.63')*D*D,q('.072')):
        for lam in (q('.16'),q('.31')):
            c=coeffs(P.subs({R:rface,l:lam}).subs(z,q('.26')*x),x)
            if rface==q('.072'):
                low=[q('6.61'),-q('2.034'),-q('3.724')]
                assert c[0]-sum(abs(v) for v in c[11:])>=low[0]
                assert c[1]>=low[1] and c[2]>=low[2]
                assert all(v>=0 for v in c[3:11])
            else:
                low=[q('1.027'),-q('1.607'),q('.559'),q('.122')]
                assert c[0]-sum(abs(v) for v in c[11:])>=low[0]
                assert c[1]>=low[1] and c[3]>=low[3]
                assert c[2]+sum(min(0,c[i]) for i in range(4,11))>=low[2]
            lp=sum(v*x**i for i,v in enumerate(low))
            assert all(v<0 for v in bern(s.diff(lp,x),x,0,1))
            assert lp.subs(x,1)>0
            print('G313b exact lower polynomial PASS',rface,lam,'endpoint',float(lp.subs(x,1)))
    table={1:[[129,-540,660,173,-330,0,11],[183,-541,558,175,-299,0,11],[293,-672,479,214,-286,0,11],[346,-673,377,216,-254,0,11]],0:[[166,-635,721,308,-542,32,22],[306,-638,519,310,-471,32,22],[428,-873,469,443,-485,32,22],[569,-876,268,445,-414,32,22]]}
    for row in (1,0):
        P,ca,E=terminal(False,row);zs=q('.347') if row else q('.490');rs=q('.10') if row else q('.164')
        for idx,(rr,ll) in enumerate((rr,ll) for rr in (0,rs) for ll in (q('.085'),q('.31'))):
            c=coeffs(P.subs({R:rr,l:ll}).subs(z,zs*x)*1000,x);p=table[row][idx]
            assert c[0]-sum(abs(v) for v in c[11:])>=p[0]
            assert all(c[i]>=p[i] for i in range(1,7)) and all(v>=0 for v in c[7:11])
            bs=bern(sum(v*x**i for i,v in enumerate(p)),x,0,1,8)
            assert min(bs)>0
            print('G314 exact degree-eight certificate PASS',row,rr,ll,'minimum',float(min(bs)))
        assert all(v<0 for v in bern(ca,z,0,zs))
        assert s.Poly(P,l).degree()==1

def gradient(kind):
    B=q('.25');g=q('.49');ell=g*B;rho=B+h;H=q('.016')+q('.205')*h;T=q('1.016')
    if kind=='R273':
        e=q('.02875');K=q('1.07');j=q('.153');err=q('.0008');gg=q('.242');dn=q('.0062')
        N0=ell**2+q('.000036')+q('.014375')*h+q('.08625')*h*h
        constant=q('.080');rs=q('.75');ws=q('.35');ds=q('.31')
    else:
        below=kind=='R275a';e=q('.0195') if below else q('.01825');K=q('1.049');j=q('.1275')
        err=q('.00024') if below else q('.00023');gg=q('.164') if below else q('.154');dn=q('.0024') if below else q('.0022')
        N0=ell**2+(q('.000025') if below else q('.000023'))+(q('.00975') if below else q('.009125'))*h+(q('.0585') if below else q('.05475'))*h*h
        constant=q('.072')+(q('.018')*q('.0676') if below else 0);rs=q('.63');ws=q('.31');ds=q('.25')-(q('.018') if below else 0)
    Np=B*(rho+ell);Nm=B*(B+ell)
    X0=ell**4+2*h*rho**3*e+(rho+err)**2*e*j*j
    Yp=Np*(rho*rho+ell*ell);Ym=Nm*(B*B+ell*ell)
    Z=K*K*T*rho*rho*(1+2*j*rho*T)*e*e+(rho+err)**2*e*gg*(2*j+gg*(q('.24') if kind=='R273' else q('.12')))
    if kind=='R273':
        C=(constant-q('.233')*(q('.128')+h)-q('.10125')*rho**4-rho*rho/4-N0)*H-(H*H+X0)/2
        Ap=(rs-Np)*H-Yp/2;Am=(ws-Nm)*H-Ym/2
        PP=(ds-q('.233')*q('.245')-q('.005')-q('.045')-dn)*H-Z/2
        slope=q('.415');quad=q('.110');cubic=q('2.94');end=q('.153');join=q('.01')
    else:
        qq=q('.23');F0=(j+h)/q('.38');a=q('.088') if below else q('.084')
        eta=q('.717') if below else q('.69');fit=q('.212') if below else q('.208');osc=q('.166') if below else q('.156')
        Q0=B*B*(eta-g*g*(1-e))+q('.000001')
        C=(constant-(q('.095')+Q0/q('.38'))*(j+h)-(1-qq)**2*a*a*rho**4/q('.14')-(1+qq)*(rho*rho/4+N0))*H-(1-qq)*(H*H+X0)/2
        Ap=(rs-(1+qq)*Np+q('.0648')*F0)*H-(1-qq)*Yp/2
        Am=(ws-(1+qq)*Nm+q('.0474')*F0)*H-(1-qq)*Ym/2
        PP=(ds-fit*osc-q('.0005')-q('.035')-(1+qq)*dn-(q('.003') if below else q('.0027')))*H-(1-qq)*Z/2
        slope=q('.423') if below else q('.424');quad=q('.167');cubic=3;end=q('.12');join=q('.005') if below else q('.002')
    J=s.expand(C+slope*h*Ap);diff=s.expand(4*h*h*Ap*PP*(quad+cubic*h)-J*J)
    assert min(bern(Ap,h,0,end))>0 and min(bern(PP,h,0,end))>0 and min(bern(Am,h,0,end))>0
    jc=coeffs(J,h);assert all(v<0 for v in jc[1:]);assert J.subs(h,join)>0
    signs=''.join('+' if v>0 else '-' if v<0 else '0' for v in coeffs(diff,h))
    assert signs=='-+++++-----'
    assert diff.subs(h,join)>0 and diff.subs(h,end)>0
    print(kind,'gradient sign proof PASS',signs,float(J.subs(h,join)),float(diff.subs(h,join)),float(diff.subs(h,end)))

if __name__=='__main__':
    check_terminals()
    for kind in ('R273','R275','R275a'): gradient(kind)

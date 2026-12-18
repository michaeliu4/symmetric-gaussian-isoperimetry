"""Optional exact-arithmetic expansion of the two R168 signs; no quadrature."""
import sympy as S
from math import comb
R=S.Rational
t,r,A,B,e,a=S.symbols("t r A B e a")
groups=[(".790",".320",".100",".317",".10",".28",".17",".10"),
        (".840",".330",".316",".50",".25",".20",".50",".50"),
        (".940",".385",".577",".708",".50",".09",".55",".55"),
        ("1.065",".420","1","1","1","0",".55",".55")]
def coeff(i,j,d,x=0,y=1):
    return sum(R(comb(i,k)*comb(j,k),comb(d,k))*x**(j-k)*(y-x)**k
               for k in range(min(i,j)+1))
def fmt(L):
    return '('+', '.join(str(round(float(z),9)) for z in L)+')'
for row in groups:
    m,n,lo,hi,cap,C,cut0,cut1=map(R,row)
    r0=R(".065")*hi
    lam=1-r
    p=1+lam*t*t
    g=1+m*(t-1)+n*(t-1)**2
    w=(t-1)*(1+lam*t)
    G=w.diff(t)*g-w*g.diff(t)
    N=-A*lam*t*(2*t*G*g+t*t*p*(G.diff(t)*g-2*G*g.diff(t)))+(p**2+r*t*(lam*t*t-1))*p*g*G+lam*t*p*p*g*g*w
    N+=lam*t*(B*p+2*r*t)*(w-e*g)*g**2
    H=S.Poly(N*((p+4*lam*t*t)*g+3*t*p*g.diff(t))-N.diff(t)*t*p*g,t,r,A,B,e)
    assert H.degree_list()==(13,5,1,1,1)
    vals=[]
    for upper in [False,True]:
        low=100
        for i in range(14 if upper else 17):
            for j in range(6):
                vec=[R(0)]*5
                for (k,l,da,db,de),v in H.terms():
                    tag=4 if db*de else 3 if de else 2 if db else 1 if da else 0
                    v*=comb(k,i) if upper else coeff(i,k,16)
                    vec[tag]+=v*coeff(j,l,5,0,r0)
                z,dq,db,de,df=vec
                low=min(low,z+min((1 if lo==1 else 0)*dq,cap*dq)+R(".065")**2*(min(0,db)+min(0,-df/2,df/5))+min(-de/2,de/5))
        assert low>0
        vals.append(low)
    print("ODE",m,fmt(vals))
    L=R(8,23)
    for upper,cut in [(False,cut0),(True,cut1)]:
        d0,d,N,D=(R("1.0025"),1-R(".11")*a*a,7+t,8*t) if upper else (1-R(".005")*a,1+C*a*a,8,1+7*t)
        F=R(".14")*(a-R(".066"))**2*g*D+w*(d*D-(d0-L*lam)*N*g-L*lam*t*t*g*D)+(R(".98")*lam+lam**2*t*t-R(".015")*(1+t))*(t-1)**2*g*D
        poly=S.Poly(F,t,a,r)
        assert poly.degree_list()==(7,2,2)
        vals=[]
        for tail in [False,True]:
            low=100
            for i in range(8):
                for j in range(3):
                    for k in range(3):
                        out=0
                        for (u,v,z),cc in poly.terms():
                            m0=u if upper else 7-u
                            mult=sum(comb(m0,h)*(comb(7-h,i-h)*cut**h if not tail else (cut**(h-i)*comb(h,i) if h>=i else 0)) for h in range(0 if tail else 0,m0+1 if tail else min(i,m0)+1))
                            out+=cc*mult*coeff(j,v,2,lo,hi)*coeff(k,z,2,0,r0)
                        low=min(low,out)
            assert low>0
            vals.append(low)
        print("scalar",m,"right" if upper else "left",fmt(vals))
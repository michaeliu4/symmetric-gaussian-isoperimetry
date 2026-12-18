"""Optional exact-arithmetic expansion of the two R171 signs; no quadrature."""
import sympy as S
from math import comb
R=S.Rational
t,r,A,B,e,a=S.symbols("t r A B e a")
groups=[(".785",".330",".100",".300",".09",".28",".12",".12")]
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
                low=min(low,z+min((1 if lo==1 else 0)*dq,cap*dq)+R(".065")**2*(min(0,db)+min(0,-df*R('.06'),df*R('.02')))+min(-de*R('.06'),de*R('.02')))
        assert low>0
        vals.append(low)
    print("ODE",m,fmt(vals))

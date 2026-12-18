"""Independent exact low-support tail check for S99y/v/t.
Expand the cleared form, verify its actual degree, and only then convert
powers to Bernstein coefficients. Requires python-flint. No input files.
The p>=1 comparison is separate and analytic.
"""
from flint import fmpq as Q, fmpq_mpoly_ctx as C, fmpq_mat as M
from fractions import Fraction
from math import comb
from functools import cache
if not __debug__:raise RuntimeError("Assertions required")
def q(x):
    y=Fraction(x)
    return Q(y.numerator,y.denominator)
def qs(x):return tuple(q(t) for t in x.split())
s,p=C.get(('s','p')).gens()
@cache
def bmat(n,l,h):
    # Row i contains coefficients of each monomial in the ith Bernstein output.
    return M([[sum(Q(comb(i,k)*comb(j,k),comb(n,k))*l**(j-k)*(h-l)**k
                for k in range(min(i,j)+1)) for j in range(n+1)] for i in range(n+1)])
def cleared(tag,top,tg):
    # s=1/L, P=1/4+s, R=Bmax/4+s.  top is the upper p endpoint.
    # Multiply by p*(tau*p+ab)*P^6*R^4 after division by L^2.
    d0,rb,m0,m1,beta,ab,tau,small,c0,g1,g2,g3,g4,g5,J,Rd,j1,r1,wall=qs({
        'S99y':'1.235 .29775 2.625 1.92 .16 .0874 .310 .379 .021 1.477 .171 1.419 2.740 .64 3.834 2.887 .254 .247 1.22',
        'S99v':'1.195 .29 2.38 1.55 .16 .0744 .338 .392 .018 1.212 .120 1.346 2.668 .64 4.683 3.526 .247 .234 1.32',
        'S99t':'1.169 .277 2.918 1.98 .17 .07099 .3473 .3473 .014 1.095 .099 1.224 2.544 .68 5.531 4.425 .236 .241 0'
    }[tag])
    if top<=q('.60'): tau=small
    assert g5==4*beta and min(tau,ab,tg,top)>0
    J=max(J,q('.425')*(wall/top)**2)
    Rd=max(Rd,2*beta*(wall/top)**2)
    P=s+Q(1,4); R=s+rb; T=tau*p+ab; M0=m0*R**2-m1*s**2
    D=1+s*(d0-p*p); root=(D+tg**2*s)/(2*tg)
    I=R**3 if tag=='S99t' else R**3-(s*p)**3
    expr=(p*J-j1)*T*P**2*R**4*(s*(P**2-(p*s)**2))**2
    expr+=T*P**6*R**4*(p**4*(p*Rd-r1)-g5*p**5*s*D-c0*p**3)
    expr-=p*P**6*R*I*s*(g1*root*T+g2*p*D)
    expr-=p*T*(g3*p**4*D*s**7*R**4+g4*p*p*M0*s*root*P**6*R**2+p**6*M0**2*s**2*P**6)/q('4.6')
    if tag=='S99y':
        lo=q('.2555')+s*(1-p); hi=q('.29775')+s*(1-p); y=q('2.176')*s
        inner=p**4*M0*root+(q('1.370')*D+y*hi*p**4*D)*R**2
        expr+=p**3*y*T*P**6*R**2*(q('9.022')*lo**2*R**2-q('.870')*hi*s*inner)
    return expr

for tag in ['S99y','S99v','S99t']:
    slopes=qs('6 3.3 2.8 2 1.5')
    pgrid=qs('.347 .36 .37 .39 .60 1' if tag=='S99y' else '.35 .36 .37 .39 .60 1')
    sgrid=qs('0 .04 .125 .20 .45')+(Q(5,8) if tag=='S99y' else Q(2,3),)
    n,m=(17,14) if tag=='S99y' else (14,10)
    if tag=='S99t': sgrid=(Q(0),Q(5,6));pgrid=qs('.359 1');slopes=(Q(2),)
    mins=[]; degrees=set()
    for low,top in zip(pgrid,pgrid[1:]):
        for l,h,tg in zip(sgrid,sgrid[1:],slopes):
            poly=cleared(tag,top,tg)
            a,b=map(int,poly.degrees())
            assert a<=n and b<=m
            degrees.add((a,b))
            z=poly.to_dict()
            coeff=M([[z.get((i,j),0) for j in range(m+1)] for i in range(n+1)])
            sign=min((bmat(n,l,h)*coeff*bmat(m,low,top).transpose()).entries())
            assert sign>0
            mins.append(sign)
    assert len(mins)==(1 if tag=='S99t' else 25)
    print(tag,'degrees',sorted(degrees),'cells',len(mins),'minimum',min(mins),flush=True)

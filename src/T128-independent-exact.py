# Independent exact replay of the upper T127 range (T128).
import sympy as S
from fractions import Fraction as F
from math import comb
from functools import lru_cache
x,a,t=S.symbols('x a t'); p=1+x*x
r=lambda z:S.Rational(str(z))
B=r('.06454')
q0=[r(v) for v in ['1.4143','.382','2.244','9.57','-6.048','9.310','-1.065','1.668','.001']]
q1=[r(v) for v in ['1.4143','.001','5.210','-.733','4.303','3.643','-.478','1.736','.001']]
Q0=sum(c*x**i for i,c in enumerate(q0)); Q1=sum(c*x**i for i,c in enumerate(q1))
q=(1-a)*Q0+a*Q1
T=p*S.diff(q,x)-8*x*q
J=p*S.diff(T,x)-10*x*T
D=q-r('1.5')*p**4
R=p**3*(x*q+T)-a*a*(2*x*x*T+x**3*J)+a*B*t*x*p*((x*x-1)*T+2*x*D)+B**2*t*t*x*p**2*D

@lru_cache(None)
def bc(n,d,i,l,h):
    return sum(F(comb(d,j)*comb(i,j),comb(n,j))*l**(d-j)*(h-l)**j for j in range(min(d,i)+1))
def expand_coeffs(expr,variables):
    return [(ds,F(v)) for ds,v in S.Poly(expr,*variables).terms() if v]
def margin(expr,variables,ranges,degrees,prohibit_zero=True):
    powers=expand_coeffs(expr,variables)
    from itertools import product
    out=[]
    for inds in product(*(range(d+1) for d in degrees)):
        if len(degrees)==3:
            t0=inds[0]
        sm=F(0)
        for ex,v in powers:
            prodval=v
            for n,d,i,(l,h) in zip(degrees,ex,inds,ranges):
                prodval*=bc(n,d,i,l,h)
                if not prodval: break
            sm+=prodval
        if prohibit_zero: assert sm>0
        out.append((inds,sm))
    return out
summary=[]
for l,h in [('0','.5'),('.5','1'),('1','2')]:
    rows=margin(R,(a,t,x),[(F(0),F(1)),(F(0),F(1)),(F(l),F(h))],[3,2,15])
    vals=[min(y for i,y in rows if i[0]==k) for k in range(4)]
    summary.append(vals)
    print('residual',l,h,[float(v) for v in vals])
Powers=S.Poly(R.subs(x,x+2),x)
tail=[None]*4
for j in range(16):
    coeff=Powers.nth(j)
    res=margin(coeff,(a,t),[(F(0),F(1)),(F(0),F(1))],[3,2])
    for idx,v in res:
        i=idx[0]
        tail[i]=v if tail[i] is None else min(tail[i],v)
print('residual shifted tail',[float(v) for v in tail])
targets=[['.00142','.01148','.00194','.001'],['.930','.031','.106','.034'],['.241','.545','6.90','.254'],['.001','.001','.001','.001']]
for got,want in zip(summary+[tail],targets): assert all(g>=F(w) for g,w in zip(got,want))

h0=r('1.215');k0=r('.2692')
s0=r('1')
for e,d in [('1.03','-.8'),('1.65','-.4')]:
    e,d=r(e),r(d)
    h0+=d*(e-s0); k0-=d*d*(e-s0)*(1+r('.089')*(e+s0)/2);s0=e
assert h0==r('.943') and k0==r('.137234976')
mins0=['.209','210','2538','16596','319664','.046']
mins1=['.254','30','437','3271','76458','.011']
for (e,d),m0,m1 in zip([('2','-.3'),('2.5','-.2'),('3','-.14'),('4','-.10'),('5','-.06'),('999','0')],mins0,mins1):
    e,d=r(e),r(d)
    h=h0+d*(x-s0);k=k0-d*d*(x-s0)*(1+r('.089')*(x+s0)/2)
    c=r('.455');mu=r('.35')
    P=mu**2*x+2*mu*c-k; w=1-B*(x if e<=4 else 4)
    V=p**4*(4+(1-x*x)*(h*h-c*c-x*k))
    n0=V-4*Q0
    n1=w*(V-4*Q1)-B*x*x*p**4*(r('1.015')*x*h*h+w*P)
    if e==999:
        vals=[min(F(z) for z in S.Poly(expr.subs(x,x+s0),x).all_coeffs()) for expr in (n0,n1)]
    else:
        vals=[min(v for _,v in margin(expr,(x,),[(F(s0),F(e))],[14])) for expr in (n0,n1)]
    assert vals[0]>=F(m0) and vals[1]>=F(m1)
    print('transfer',float(s0),('infinity' if e==999 else float(e)),[float(v) for v in vals])
    h0=h.subs(x,e); k0=k.subs(x,e);s0=e
print('T128 verified: 4 residual regions and 6 transfer regions, each with complete Bernstein or shifted-power positivity.')

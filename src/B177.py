from fractions import Fraction as Q
from math import comb
import sympy as S

x=S.symbols('x')
c=S.Rational(58,100); u=1+x*x; z=x*x/u; p=1-z
h=x/u
# k=2. Here h=t*sqrt(1-t*t).
a=(1+c-2*z)*p+z*(1+c-z)**2/c
e=p+z*(1+c-z)/c
g=z*z/c
L=3*c-z; R=L+4*h
forms=[L-a,L+a,R-a-2*e*h-g*p,R+a+2*e*h+g*p,L*R-(a+e*h)**2]
X=Q('.362')
assert X*X>Q('.34')**2/(1-Q('.34')**2)

def coeff(poly,lo,hi,N):
    cfs=list(reversed(S.Poly(poly,x).all_coeffs()))
    aa=[Q(0)]*(N+1)
    for i,c in enumerate(cfs):
        c=Q(int(c.p),int(c.q))
        for j in range(i+1):
            aa[j]+=c*comb(i,j)*lo**(i-j)*(hi-lo)**j
    return [sum(aa[i]*Q(comb(j,i),comb(N,i)) for i in range(j+1)) for j in range(N+1)]
for j,f in enumerate(forms):
    degree=12 if j==4 else 6
    p = S.Poly(S.cancel(f*u**(degree//2)),x)
    # Fixed four rational intervals and a simple convex-combination certificate.
    m=min(min(coeff(p,X*Q(i,4),X*Q(i+1,4),degree)) for i in range(4))
    print(j+1,p.degree(),float(m))
    assert m>0

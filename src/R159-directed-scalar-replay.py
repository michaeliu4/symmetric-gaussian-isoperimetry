"""Optional direct rational check of Reflections R159, final displayed table."""
import sympy as S
from math import comb
from fractions import Fraction as F
s,v,A,B,K,J=S.symbols("s v A B K J")
u=1-v; x=1/u-u
p=1+s**2
c=S.Rational(2,3)
g=1+c*(s-u)
w=s*s+x*s-1
T=S.cancel((2*s+x)*g-2*c*w)
N=-A*s*(2*s*T*g+s*s*p*(S.diff(T,s)*g-3*c*T))+(p**2+s*x*(s*s-1))*p*g*T+s*p**2*g**2*w+s*((B*p+2*x*s)*w*g**2-(J*p+2*K*s)*g**4)
N=S.cancel(u*u*N).expand()
P=S.Poly(N*((p+4*s*s)*g+4*c*s*p)-S.diff(N,s)*s*p*g,s,v,A,B,K,J)
assert P.degree_list()==(10,7,1,1,1,1)
box=[(0,1),(0,F('.1444')),(-20,F('.75')),(F('-7.6'),F('.285'))]
lower=[[.14,.29,.50,.77,.98,1.02,.75,.54,3.38,4.31,9.17],[9.17,48,115,171,190,108,29,4.79,.81,.32,.073]]
for row in (0,1):
    for k in range(11):
        def coeff(l):
            t=[0]*5
            for (i,j,*vv),a in P.terms():
                assert sum(vv)<=1
                ix=vv.index(1)+1 if any(vv) else 0
                a*=comb(i,k) if row else F(comb(k,i),comb(10,i))
                a*=F(comb(l,j),comb(7,j))*F('.18')**j
                t[ix]+=a
            return t[0]+sum(min(a*L,a*R) for a,(L,R) in zip(t[1:],box))
        m=min(coeff(l) for l in range(8))
        print(row,k,m)
        assert m>=F(str(lower[row][k]))

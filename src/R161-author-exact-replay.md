```python
import sympy as s
from math import comb
def f(x): return s.sympify(x,rational=True)
def BERN(X,degs,cuts=(.665,.772,1)):
    Y,H=s.symbols("Y H")
    for u,v in zip(cuts,cuts[1:]):
        p=s.Poly(s.cancel(X).subs({y:f(str(u))+(f(str(v))-f(str(u)))*Y,b:(3+H)/20}),Y,H)
        dy,db=degs
        assert p.degree(Y)<=dy and p.degree(H)<=db, (p.degree(Y),p.degree(H),dy,db)
        mn=min(sum(c*s.Rational(comb(j,i)*comb(t,k),comb(dy,i)*comb(db,k)) for (i,k),c in p.terms()) for j in range(dy+1) for t in range(db+1))
        print(round(float(mn),9),end=' ')
    print()
y,b=s.symbols("y b")
g=f('.484')
w=f('1.328-1.08*y')
B=b*b*y
e=(1/g+b)*(1-w)**2
eps=(1+b*y)*(y/g-1)*w*w
D0=1+2*w*(y/g-1)+w*w*(1-(2+b*y)*y/g)
C=(1+g*b)**2
J=C*D0+e*(y-g)*(2+b*(g+y))
A,H,W=f('1.219'),f('0'),f('2.35')
d=f('.330')
BERN(J,(4,3),(.665,1));BERN(C-A*b*b*J,(4,5),(.665,1))
for o in map(f,['.657','.76']):
    for L in [0,f('2.284*(1-y)')]:
        Y1=C*(d+B-eps*(1-B)-e*(1+b/o)*(1-y)-(D0*b*b-b*e/o)*L)-J*b*b*(A*(d+B-b*b*L)+H+W*L)
        BERN(Y1,(5,7))
        if L==0: print(float(Y1.subs({y:f('.665'),b:f('.15')})))
```
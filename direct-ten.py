"""Rational tests for the ten-dimensional comparison using the R143 arrays."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
import ast
if not __debug__: raise RuntimeError('Run without -O')
path=Path(__file__).resolve().parent/'replays/ten/R143-rank-ten-knot-directed-replay.py'
raw,=[ast.literal_eval(n.value) for n in ast.parse(path.read_text()).body
      if isinstance(n,ast.Assign) and getattr(n.targets[0],'id',None)=='row']
a=[F(t,10**12) for t in raw[1]]
c=[F(t,10**17) for t in raw[2]]
assert len(a)==43 and len(c)==58
r0,r1,u0,rmax=map(F,['3.17213','3.17214','2.27','19.3'])
assert -F('.7')<4*(u0-r1)/(u0+3)<4*(rmax-r0)/(rmax+3)<F('2.9')
assert 0<c[57]<F('.66') and 0<4*c[1]<(r0+3)*F('.55309889')
assert F('.55309889')/(1-F('.56496671'))>F('1.2701')
assert F('.55309891')/F('.56496671')<F('.9791')
assert F('.341')+2*F('.66')*F('.6')<F('1.27')
def controls(p,l,h):
    q=[sum(p[j]*comb(j,i)*l**(j-i) for j in range(i,10))*(h-l)**i for i in range(10)]
    return [sum(q[i]*comb(k,i)/comb(9,i) for i in range(k+1)) for k in range(10)]
for R in [r0,r1]:
    for endpoint in ['diagonal','inradius']:
        p=[F(0)]+a[:9]
        if endpoint=='inradius':
            # (r-u0)e^3 = (R-u0+(3+u0)s/4)(1-s/4)^2
            for i,b in enumerate([R-u0,(3+u0)/4]):
                for j,v in enumerate([F(1),-F(1,2),F(1,16)]):
                    for k,w in enumerate(a[23:29]):
                        p[i+j+k]+=b*v*w
        top=max(max(controls(p,F(k,10),F(k+1,10))) for k in range(-7,29))
        assert top < F('.576')
        print('PASS',R,endpoint,'maximum Bernstein coefficient below .576')
print('PASS mass error, tube slope, and strict comparison')


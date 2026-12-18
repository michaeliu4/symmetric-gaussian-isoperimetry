# T157b exact rank envelope. Python 3, sympy and numpy.
from sympy.polys.rings import ring
from sympy import QQ
from math import comb,lcm
from functools import lru_cache
import numpy as np
from fractions import Fraction as Fr
R,i,j,k=ring('i,j,k',QQ)
def q(a):return QQ(Fr(str(a)).numerator,Fr(str(a)).denominator)
@lru_cache(None)
def lift(n):
    d=lcm(*(comb(n,j) for j in range(n+1)))
    return d,np.array([[comb(j,i)*(d//comb(n,i)) for i in range(n+1)] for j in range(n+1)],dtype=object)
def bern(f,dd=None):
    f=R(f)
    assert f
    if dd is None:dd=[max(e[j] for e in f)+1 for j in range(3)]
    mat=np.zeros(dd,object)
    d=lcm(*(int(x.denominator) for x in f.values()))
    for e,c in f.items():mat[e]=int(d*c)
    for h in dd:
        z,n=lift(h-1);d*=z
        mat=np.moveaxis((n@mat.reshape((h,-1))).reshape(mat.shape),0,-1)
    return mat,d

def lower(f):
 M,d=bern(f,[8,10,1]);return M.min()/d
for yl,yh in [(q(.65),q(.72)),(q(.72),q(.76)),(q(.76),q(.80)),(q(.80),q(.84)),(q(.84),q(.89)),(q(.89),q(.93)),(q(.93),1)]:
 y=yl+i*(yh-yl);b=q(.15)+q(.05)*j;B=b*b*y;g=q(.487)
 w=q(1.67)-q(1.5)*y if yh<=q(.8) else q(2.263)-q(2.25)*y
 be=(y/g-1); e=(1/g+b)*(1-w)**2
 eps=(1+b*y)*be*w*w
 D=1+2*w*be+w*w*(1-(2+b*y)*y/g)
 C=(1+g*b)**2;J=C*D+e*(y-g)*(2+b*(g+y))
 def target(X):
  E=1-y-q(.118)*b*b
  return min(lower(C*(X+B-eps*(1-B)-e*(1+b/o)*E-(D*b*b-b*e/o)*L)-J*b*b*(q(1.219)*(X+B-b*b*L)+q(2.27)*L))
    for L in [0,q(1.733)*E] for o in [q(.657),q(.76)])
 print(yl,'%.9f'%lower(J),'%.9f'%lower(C-q(1.219)*b*b*J),*[round(target(X),7) for X in [q(.323),q(.290)-q(.88)*(y-q(.84)),q(.213)-q(1.78)*(y-q(.90)),q(.105)-q(2.3)*(y-q(.95)),q(.031)-q(2.65)*(y-q(.98))]])

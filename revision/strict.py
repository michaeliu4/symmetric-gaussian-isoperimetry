"""Direct integrated Taylor verification, independently of recurrence in G289.py.
All branch decisions are exact fractions; displayed decimals are not used as proofs.
"""
from fractions import Fraction as Q
from math import prod
import json
from pathlib import Path

def atan(d,n):return sum((Q((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(n)),Q(0))
pl=16*atan(5,42)-4*atan(239,43);pu=16*atan(5,43)-4*atan(239,42)
cl=Q('.79788456080286535587989211986876');cu=Q('.79788456080286535587989211986877')
assert cl*cl*pu<2<cu*cu*pl

def evals(k,r):
    c0,c1=(cl,cu) if k%2 else (Q(1),Q(1))
    den=prod(range(k-2,0,-2));c0/=den;c1/=den
    # Odd partial sum is below exp(-x), even above, for every x>=0.
    t=Q(1);s=Q(1);h=Q(1,k)
    for j in range(1,80):
        t*=-r*r/(2*j);s+=t;h+=t/(k+2*j)
    slo,hlo=s,h;t*=-r*r/160;s+=t;h+=t/(k+160)
    assert slo>0 and hlo>0
    return c0*r**k*hlo,c1*r**k*h,c0*r**(k-1)*slo,c1*r**(k-1)*s

for r in range(2,10):
 import math
 y=Q(math.isqrt((r+1)*10**14)-1,10**7)
 assert r-1<y*y<r+1
 l,h,_,density=evals(r,y)
 lo=Q(1,2);hi=Q(5)
 for j in range(28):
  mid=(lo+hi)/2
  if evals(r-1,mid)[1]<l:lo=mid
  else:hi=mid
 assert lo*lo>r-2
 out=evals(r-1,lo)
 g=evals(r,y)[2]-out[3]
 print(r,float(y),float(l),float(lo),float(g))
 assert g>Q([65,36,22,15,10,8,6,5][r-2],10000) and l>Q(1,2) and h<1 and out[1]<l

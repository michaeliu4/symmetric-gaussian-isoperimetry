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

def bracket(k,m):
 lo=Q(2);hi=Q(5)
 for i in range(45):
  mid=(lo+hi)/2; a,b,*_=evals(k,mid)
  if a>m:hi=mid
  else:assert b<m;lo=mid
 assert lo*lo>k-1
 return lo,hi,evals(k,hi)[2],evals(k,lo)[3]
for k,x,y in [(7,'.57428','.57430'),(8,'.56916','.56918')]:
 for i,m in enumerate([Q(x),Q(y)]):
  a,b=bracket(k,m),bracket(k+1,m)
  print(k,m,*(float(t) for t in [a[2]-b[3],b[2]-a[3],b[2],b[1]-k/b[1]]))
  assert (a[2]-b[3] if i==0 else b[2]-a[3])>Q('0.00000005')
  if k==7 and i==1:
   assert b[2]>Q('.54973') and b[1]-k/b[1]<Q('.37993') and b[2]-a[3]>Q('5.48e-8')
  if k==7 and i==0:assert a[2]-b[3]>Q('1.20e-7')

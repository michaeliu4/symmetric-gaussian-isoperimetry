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


# Reuse the previously independently derived direct integral helper above.
# These new rows are B158, not those checked in the cap's original run.
rows=[
(16,'.548023 4.0017623963 4.0017623966 4.1273841644 4.1273841647','.548024 4.0017641880 4.0017641885 4.1273859561 4.1273859566','.25083684','.25341739','.9658','.25341390','.24988991'),
(15,'.549663 3.8749198365 3.8749198369 4.0047020485 4.0047020489','.549664 3.8749216296 3.8749216301 4.0047038416 4.0047038421','.25910','.26195','.9637','.26194185','.25807000'),
(14,'.551483 3.7437997405 3.7437997409 3.8781847740 3.8781847745','.551484 3.7438015351 3.7438015357 3.8781865687 3.8781865692','.26824','.27140','.9612','.27139176','.26711000'),
(13,'.553517 3.6079374458 3.6079374463 3.7474519881 3.7474519887','.553518 3.6079392422 3.6079392429 3.7474537845 3.7474537852','.27842','.28195','.9583','.28193740','.27717000')]
cert=[]
for k,low,high,p0,p1,r0,pk,xk in rows:
 gaps=[]
 for side,raw in enumerate([low,high]):
  mass,a,b,c,d=map(Q,raw.split());A,B,C,D=evals(k,a),evals(k,b),evals(k+1,c),evals(k+1,d)
  assert a*a>k-1 and c*c>k
  assert A[1]<mass<B[0] and C[1]<mass<D[0]
  gap=B[2]-C[3] if side==0 else D[2]-A[3];assert gap>0;gaps.append(gap)
  if side==0:
   assert Q(p0)<c-k/c and Q(pk)<a-(k-1)/a and 1/a<Q(xk)
  else:
   assert b-(k-1)/b<Q(p1) and Q(r0)<1/(d*d-k)
 cert.append({'k':k,'gap_fractions':list(map(str,gaps)),'gap_decimals':list(map(float,gaps))})
 print(k,*map(float,gaps))
Path(__file__).with_suffix('.json').write_text(json.dumps(cert,indent=2))
print('ALL EXACT FOUR-TIE CHECKS PASSED')

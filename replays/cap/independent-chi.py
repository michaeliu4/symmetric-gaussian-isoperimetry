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

rows=[
(9,'.564966709 3.0040487569475 3.0040487569485 3.1721333206765 3.1721333206775','.564966719 3.0040487750275 3.0040487750285 3.1721333387565 3.1721333387575','.33492',34),
(10,'.561438664 3.1657613555325 3.1657613555335 3.3250968646035 3.3250968646045','.561438674 3.1657613735745 3.1657613735755 3.3250968826455 3.3250968826465','.31766',38),
(11,'.558424322 3.3196630002695 3.3196630002705 3.4714853324225 3.4714853324235','.558424332 3.3196630182815 3.3196630182825 3.4714853504335 3.4714853504345','.30281',42),
(12,'.555810854 3.4667814057415 3.4667814057425 3.6120607827045 3.6120607827055','.555810864 3.4667814237275 3.4667814237285 3.6120608006905 3.6120608006915','.28985',46),
(17,'.546534 4.124717062921 4.124717062931 4.246554203675 4.246554203685','.546537 4.124722434762 4.124722434772 4.246559575516 4.246559575526',None,None)]
cert=[]
for k,low,high,b,cap in rows:
    gaps=[]
    for side,raw in enumerate([low,high]):
        m,l,h,r,s=map(Q,raw.split())
        A,B,C,D=evals(k,l),evals(k,h),evals(k+1,r),evals(k+1,s)
        assert l*l>k-1 and r*r>k
        assert A[1]<m<B[0] and C[1]<m<D[0]
        gap=B[2]-C[3] if side==0 else D[2]-A[3]
        assert gap>0;gaps.append(gap)
        if side==0 and b:
            assert r-k/r>Q(b)
            assert (4/Q(b)**2-1)//1==cap
        if side==1 and k==17:assert h-(k-1)/h<Q('.24568')<Q(1,4)
    cert.append({'k':k,'density_gaps':list(map(str,gaps)),'pressure_lower':b,'cap':cap})
    print(k,'density-gap lower bounds',*map(float,gaps),'cap',cap)
assert sum(48-k for k in range(9,17))==284
assert sum(48-r[4] for r in rows[:4])==32
Path(__file__).with_name('independent-chi.json').write_text(json.dumps(cert,indent=2)+'\n')
print('17/18 upper pressure < .24568; dimensions 34,38,42,46; 32 of 284 pairs removed.')

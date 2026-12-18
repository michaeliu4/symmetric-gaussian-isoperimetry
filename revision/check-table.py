"""Check the first-rank table against its printed rational enclosure recipe. Standard Python."""
from pathlib import Path
import re
from fractions import Fraction as F
from math import factorial

def atan_inv(d,n):
    return sum(F((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(n))

pi_low=16*atan_inv(5,42)-4*atan_inv(239,43)
pi_high=16*atan_inv(5,43)-4*atan_inv(239,42)
low,high=F('.79788455'),F('.79788457')
assert low**2*pi_high<2<high**2*pi_low

def bound(k,x,upper,cdf):
    c=(high if upper else low) if k%2 else F(2,k)
    return c*x**(k-1+int(cdf))*sum((-x*x/2)**i/(factorial(i)*(k+2*i if cdf else 1))
                                    for i in range(18+int(upper)))

tex=(Path(__file__).resolve().parent/'radius-table.tex').read_text()
table=tex.split(r'\label{tab:8.brackets}')[1].split(r'\end{tabular}')[0]
rows=[]
for line in table.splitlines():
    row=re.findall(r'[0-9]+(?:\.[0-9]+)?',line)
    if len(row)!=5:continue
    m,k,x,a,b=map(F,row)
    assert k.denominator==1 and 1<=k<=4
    k=int(k)
    y=x+F('.00002')
    assert x**2>k-1
    assert bound(k,x,True,True)<m-F('.000002')
    assert bound(k,y,False,True)>m+F('.000002')
    assert a<bound(k,y,False,False)<bound(k,x,True,False)<b
    rows.append((m,k,a,b))
assert len(rows)==8
for mass,win,others in [('.670',2,[1,3]),('.630',3,[2,4]),('.616',4,[3])]:
    row={k:(a,b) for m,k,a,b in rows if m==F(mass)}
    assert all(row[win][1]<row[j][0] for j in others)
print('All eight printed radius and density brackets and all five comparisons passed.')

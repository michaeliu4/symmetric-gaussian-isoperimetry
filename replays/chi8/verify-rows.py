from fast import *
from decimal import Decimal
import ast,contextlib
def walkrow(x,y):
 if isinstance(x,list):
  assert len(x)==len(y)
  for a,b in zip(x,y):walkrow(a,b)
 else:
  assert F(str(x))==F(str(y)),(x,y)
rows={}
orig=None
markers={}
for f in sorted(pathlib.Path('../outer').glob('*replay.py')):
 if f.name.startswith('S097'):continue
 s=f.read_text()
 o=next(a for a in ast.parse(s).body if isinstance(a,ast.Assign) and getattr(a.targets[0],'id','')=='ROWS')
 raw=s.splitlines()[o.lineno-1:o.end_lineno]
 g=module(f)
 import json
 data=json.loads('\n'.join(raw).split('=',1)[1].replace(',\n]', '\n]'),parse_float=Decimal)
 walkrow(g['ROWS'],data)
 for j,row in enumerate(data):
  n,l,h=row[:3];markers[f.stem,j]=(n,l,h)
  rows.setdefault(n,[]).append((l,h))
 print(f.name,len(data),flush=True)
 if f.name.startswith('G108'):orig=g
assert sorted(rows)==list(range(15,48))
for n,v in sorted(rows.items()):
 v.sort();assert all(x<y for x,y in v)
 assert all(i[1]==j[0] for i,j in zip(v,v[1:])),(n,v)
 assert v[-1][-1]>=Decimal('.38') or F(v[-1][-1])**2*(n+1)>=4,(n,v)
 print(n,len(v),v[0][0],v[-1][-1])
print(len(markers),'strips')
# Re-derive 4 test transforms against original degree-96 grids on uneven subdivisions.
for a,b in [(F(29,10),F(7,2)),(F(3,2),F(5,2)),(F(4),F(23,5)),(F(57,2),F(293,10))]:
 u=(a+b)/2
 for l,h in [(a,u),(u,b)]:
  q=lcm(l.denominator,h.denominator)
  g=orig['grid'](96,l,h)
  d=lcm(*(comb(96,j) for j in range(97)))
  for m in [1,21,39,79,96]:
   A=P([(-2)**j*(i+16) for i,j in enumerate(range(m+1))])
   y=Bv(g,A);z=Bv((fastgrid(l,h),),A)
   assert all(y[j]*comb(96,j)==z[j]*d for j in range(97))
print('all tests OK')

from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal as Q
import re,json,ast,csv
root=Path(__file__).resolve().parent
phase=root.parent/'outer'
floor={n:(b,r) for n,b,r in json.loads(next(phase.glob('RANK-R121*js')).read_text().splitlines()[1].split('=')[1].rstrip(';'),parse_float=Q)}
rows={}
for f in sorted(phase.glob('*replay.py')):
 if f.name.startswith('S097'):continue
 s=f.read_text()
 a=next(x for x in ast.parse(s).body if isinstance(x,ast.Assign) and getattr(x.targets[0],'id','')=='ROWS')
 raw='\n'.join(s.splitlines()[a.lineno-1:a.end_lineno])
 data=json.loads(raw.split('=',1)[1].replace(',\n]', '\n]'),parse_float=Q)
 radii,start=re.search(r'R\[n\]=(\[[.,0-9]+\])\[n-(\d+)\]',s).groups()
 yend=int(re.search(r'for y in range\(2,(\d+)\)',s)[1])
 for j,q in enumerate(data):
  n,l,h,u=q[:4]
  assert Q(str(json.loads(radii,parse_float=Q)[n-int(start)]))==floor[n][1]
  assert u>=Q('1.5') and yend-Q('.5')>=floor[n][1]
  rows[(f.stem,j)]=q[:4]
assert len(rows)==201
lines=(root/'fast.log').read_text().splitlines()
records=[]
for i,line in enumerate(lines):
 if not line.startswith('OK '):continue
 t,f,j,cpu=line.split()
 q=rows.pop((f,int(j)))
 n,l,h,u=q
 assert [F(str(x)) for x in ast.literal_eval((root/(f+'-'+j+'.ok')).read_text())]==list(map(F,q))
 p=lines[i-1].split()
 assert list(map(F,p[:4]))==list(map(F,q))
 assert p[-1]=='[]' and int(p[-2])<=12 and Q(p[-3].rstrip(']'))>Q('.00001') and Q(p[-4].rstrip(','))>Q('.000015')
 assert Q(lines[i-2].split()[1])>Q('1e-8') and Q(lines[i-2].split()[-1])>=0
 records.append((n,l,h,u,floor[n][1],f,j,p[-3][:-1],p[-2]))
assert not rows
for n in range(15,48):
 intervals=sorted((v[1],v[2]) for v in records if v[0]==n)
 assert intervals[0][0]<=floor[n][0],(n,intervals[0],floor[n])
 assert intervals[-1][1]>=Q('.38') or intervals[-1][1]**2*(n+1)>=4
 assert all(b==c for (a,b),(c,d) in zip(intervals,intervals[1:]))
with (root/'strips.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['n','b_min','b_max','u_floor','radius','routine','index','displayed_final_floor','depth']);w.writerows(sorted(records))
print('all',len(records),'passed, displayed minimum',min(Q(v[-2]) for v in records),'max depth',max(int(v[-1]) for v in records))

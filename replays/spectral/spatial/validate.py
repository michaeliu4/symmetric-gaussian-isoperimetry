from pathlib import Path
from decimal import Decimal
from fractions import Fraction
import json,hashlib
p=Path(__file__).resolve().parent
manifest=json.loads((p/'source-manifest.json').read_text())
for entry in manifest:
 actual=hashlib.sha256((p/entry['file']).read_bytes()).hexdigest()
 assert actual==entry.get('replay_sha256',entry['source_sha256']),entry['file']
jobs=json.loads((p/'jobs.json').read_text())
res=json.loads((p/'results.json').read_text()) if (p/'results.json').exists() else []
assert len({r['index'] for r in res})==len(res)
expected={
 'G213-replay.py':[[300,340,666,6938,6514],[340,380,698,6885,6409]],
 'G216-replay.py':[[300,320,648,6753,5670],[320,340,666,6726,5600],[340,380,698,6587,5411]],
 'G221-replay.py':[[258,280,601,7236,6847],[258,280,601,6735,5729],[280,300,623,7245,6832],[280,300,623,6726,5675]],
 'G226-angle.py':[[250,259,582,7273,6894],[250,259,582,6778,5793]],
 'G229-angle.py':[[140,180,473,7109,6822],[140,180,473,6683,5876],[180,220,532,7139,6822],[180,220,532,6691,5824],[220,250,569,7196,6844],[220,250,569,6723,5787]]}
verified=[]
for item in res:
 assert item['returncode']==0,item
 assert item['job']==jobs[item['index']],item
 name=item['job'][0];lines=(p/item['log']).read_text().splitlines()
 if name in expected:
  integer=[list(map(int,line.split())) for line in lines if len(line.split())==5 and all(a.lstrip('-').isdigit() for a in line.split())]
  assert len(integer)==len(expected[name]),(name,len(integer))
  for actual,req in zip(integer,expected[name]):assert actual[:3]==req[:3] and all(a>=r for a,r in zip(actual[3:],req[3:])),(name,actual,req)
  if name=='G229-angle.py':assert Fraction(next(s.split()[1] for s in lines if s.startswith('chord ')))>0
 if name=='G232-replay.py':
  margin=[Decimal(s.split()[1]) for s in lines if len(s.split())==3 and s.split()[0] in ['250','300','340','380']]
  assert len(margin)==8 and min(margin)>0
 if name=='G235-replay.py':
  rows=[list(map(int,s.split())) for s in lines if len(s.split())==5 and all(t.lstrip('-').isdigit() for t in s.split())];assert len(rows)==12
  for lo,hi,a,b in [(175,190,-658,-1723),(190,210,-2031,-3559),(210,240,-3801,-6374)]:
   rr=[r for r in rows if r[1:3]==[lo,hi]];assert len(rr)==4 and min(r[3] for r in rr)>=a and min(r[4] for r in rr)>=b
 if name=='G237-replay.py':
  rows=[s for s in lines if len(s.split())==5 and all(t.lstrip('-').isdigit() for t in s.split())];assert len(rows)==14
 if name=='G240-replay.py':
  rows=[s for s in lines if len(s.split())==6 and all(t.lstrip('-').isdigit() for t in s.split())];assert len(rows)==48
  assert Decimal(next(s.split()[1] for s in lines if s.startswith('slope ')))>0
 if name=='G241-replay.py':
  assert len(lines)==4
  assert all(len(s.split())==7 and min(map(int,s.split()[-3:]))>0 for s in lines)
 if name=='G242-replay.py':
  arm=int(item['job'][1]);assert len(lines)==[24,28,24][arm]
  assert all(len(s.split())==9 and min(map(int,s.split()[-4:]))>0 for s in lines)
 verified.append(item['index'])
print(json.dumps({'source_hashes_verified':len(manifest),'completed_validated':verified,'remaining':sorted(set(range(len(jobs)))-set(verified)),'running':json.loads((p/'running.json').read_text())},indent=2))

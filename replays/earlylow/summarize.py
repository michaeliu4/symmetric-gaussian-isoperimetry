from pathlib import Path
import ast,json
p=Path(__file__).resolve().parent
out={}
for name,col,count in [('V248.py',3,18),('S99ya-warm.py',2,38),('V247-warm.py',3,50),('T239-flint.py',0,4),('T239a-flint.py',0,5)]:
 rows=[s.split() for s in (p/(name+'.log')).read_text().splitlines() if s.strip()]
 assert len(rows)==count,(name,len(rows))
 out[name]={'base_rows':count,'leaves':sum(int(r[col]) for r in rows)}
 if name=='V248.py':
  out[name]['minimum_integer']=min(int(r[5]) for r in rows)
  assert out[name]['leaves']==7105 and out[name]['minimum_integer']==16603831
 elif name.startswith('S99ya'):
  assert len({tuple(r[:2]) for r in rows})==38
  assert all(min(float(v) for v in r[-2:])>0 for r in rows)
  out[name]['minimum_A']=min(float(r[-2]) for r in rows);out[name]['minimum_final']=min(float(r[-1]) for r in rows)
 elif name.startswith('V247'):
  assert len({tuple(r[:3]) for r in rows})==50
  assert all(min(float(v) for v in r[-2:])>0 for r in rows)
  out[name]['minimum_A']=min(float(r[-2]) for r in rows);out[name]['minimum_final']=min(float(r[-1]) for r in rows)
 else:assert all(min(float(v) for v in r[2:])>0 for r in rows)
lines=(p/'S99y.py.log').read_text().splitlines()
out['S99y.py']={'central_leaves':sum(int(s) for s in lines if s.isdigit()),'tail_rectangles':sum('/' in s for s in lines)}
assert out['S99y.py']=={'central_leaves':939,'tail_rectangles':25}
(p/'replay-summary.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))

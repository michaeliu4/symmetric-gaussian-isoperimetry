"""Read-only audit of completed transcripts; never launches a checker."""
from pathlib import Path
from collections import Counter,defaultdict
from hashlib import sha256
import json,re
p=Path(__file__).resolve().parent;src=p.parents[2]/'src'
def read(n):return json.loads((p/n).read_text())
def lines(n):return [json.loads(x) for x in (p/n).read_text().splitlines() if x.strip()]
manifest=read('remaining-large-manifest.json');records=lines('remaining.replay.jsonl')
assert len(manifest)==len(records)==1465
assert len({x['id'] for x in manifest})==len({x['id'] for x in records})==1465
mm={x['id']:x for x in manifest};rr={x['id']:x for x in records};assert mm.keys()==rr.keys()
groups=defaultdict(list)
for key,m in mm.items():
 r=rr[key]
 for field in ['program','args','locator','scope']:assert m[field]==r[field],(key,field)
 assert r['exit']==0 and not r['stderr'],key
 assert not re.search(r'\b(?:nan|inf|fail|stop|abort)\b',r['stdout'],re.I),key
 tokens=[x.split() for x in r['stdout'].splitlines() if x.strip()]
 if r['program'] in ['T203','T205']:
  N=5 if r['program']=='T203' else 13
  assert [(int(t[0]),int(t[1])) for t in tokens]==[(i,j) for i in range(N) for j in [0,1,2,3,5,6]]
  archived=[x.split() for x in (p/(r['program']+'.out')).read_text().splitlines() if x.strip()]
  assert [t[:5] for t in tokens]==[t[:5] for t in archived]
  assert all(int(t[2])>0 and 0<=int(t[3])<int(t[2]) and 0<=int(t[4])<60 for t in tokens)
 else:
  assert len(tokens)==1 and tokens[0][0]=='1',key
  _,vis,leaves,skip,depth=map(int,tokens[0][:5]);assert vis==2*(leaves+skip)-1 and leaves>=0 and skip>=0 and depth<=68,key
 groups[r['program']].append(tokens)
# The main narrowed manifest is exactly the original command list plus one pilot.
orig=read('remaining-manifest.json');assert len(orig)==1464
for old in orig:
 now=mm['LARGE16:'+old['id']]
 assert old['args']==now['args'] and old['locator']==now['locator']
 assert now['program']==old['program']+('' if old['program'] in ['T203','T205'] else '-large')
 assert now['original_expected']==old['expected']
 # Independently recover manuscript argument lists, including corrected T199b.
 if old['locator'].endswith('.md') and ':' in old['id']:
  name,num=old['id'].split(':');entries=[]
  for line in (src/name).read_text().splitlines():
   a=line.split()
   if line.startswith('    ') and len(a)>=12 and all(re.fullmatch(r'[+\-]?\d*(?:\.\d+)?',v) and v not in ['','-','+'] for v in a):entries.append(a)
  assert entries[int(num)-1]==old['args']
  assert old['program']==('T199b' if name=='T199.md' and old['args'][0]=='101' else name[:-3])
 elif old['locator'].endswith('.out'):
  raw=[x for x in (p/old['locator']).read_text().splitlines() if x.strip()];idx=int(old['id'].split(':')[-1])-1
  suffix='900000 3.4 2.5 5 1.55 .5'.split() if old['program']=='R200' else []
  assert raw[2*idx].split()+suffix==old['args'] and raw[2*idx+1].split()[:5]==old['expected']
# Check exact source correspondence and allowed one-prune variants.
for name in {r['program'] for r in records}|{'T201c','T202','B200-finite','B200-tail'}:
 raw=(p/(name+'.cpp')).read_text()
 if name.endswith('-large'):
  original=(p/(name[:-6]+'.cpp')).read_text()
  expected=re.sub(r'a\.lo\(\)>(?:\.24992|\.253421)','a.lo()>A(.22039).hi()',original)
  assert raw.split('\n',1)[1]==expected,name
  assert expected.count('a.lo()>A(.22039).hi()')==1,name
  assert (p/(name[:-6]+'.cpp')).read_bytes()==(src/(name[:-6]+'.cpp')).read_bytes(),name
 else:assert (p/(name+'.cpp')).read_bytes()==(src/(name+'.cpp')).read_bytes(),name
 assert not (p/(name+'.compile.log')).read_text().strip(),name
# Original full-aperture wedge has every exact argument and archived count.
wedge=lines('T201c.replay.jsonl');args=[x.split() for x in (p/'T201c.args').read_text().splitlines() if x.strip()]
old=[x.split() for x in (p/'T201c.out').read_text().splitlines() if x.strip()]
assert len(wedge)==len(args)==104 and {r['index'] for r in wedge}==set(range(1,105))
for r in wedge:
 i=r['index']-1;assert r['args']==args[i]==old[2*i] and r['exit']==0 and not r['stderr']
 assert r['stdout'].split()[:5]==old[2*i+1][:5]
for n in ['T202','B200-finite','B200-tail']:
 # Original .out files contain one additional trailing blank line.
 # Compare all substantive records, without omitting any numeric field.
 got=[l for l in (p/(n+'.replay.out')).read_text().splitlines() if l.strip()]
 old=[l for l in (p/(n+'.out')).read_text().splitlines() if l.strip()]
 assert got==old,n
summary=[]
for n in sorted(groups):
 toks=[t for rs in groups[n] for t in rs]
 visits=sum(int(t[2] if n in ['T203','T205'] else t[1]) for t in toks)
 summary.append(dict(program=n,invocations=len(groups[n]),output_rows=len(toks),visits=visits,depth=max(int(t[4]) for t in toks)))
result={'verdict':'PASS','original_wedge_invocations':104,'original_wedge_visits':34084680,'remaining_invocations':1465,'remaining_output_rows':sum(v['output_rows'] for v in summary),'remaining_visits':sum(v['visits'] for v in summary),'groups':summary,'checks':['exact id and argument correspondence','no duplicate or missing completion','zero exits and empty stderr','all pass flags and recursion-tree count identities','grid coverage and archived counts','one-prune source diff only','owned original source byte identity','manuscript/archived argument reconstruction','corrected T199b routing','R200 suffix preserved']}
(p/'FINAL-TRANSCRIPT-AUDIT.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))

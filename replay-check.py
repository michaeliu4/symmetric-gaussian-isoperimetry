"""Check the arithmetic index and selected completion records, not the entire proof.
Run on a disposable extraction with Python 3.12 (no -O). No network or build required.
"""
from pathlib import Path
import re,os,json,csv,sys,gzip,subprocess
from collections import Counter
from fractions import Fraction as F
root=Path(__file__).resolve().parent
os.chdir(root)
if not __debug__: raise RuntimeError('Run without -O')
def read(f):return Path(f).read_text()
def data(f):return json.loads(read(f))
def log(f):return [json.loads(x) for x in read(f).splitlines() if x.strip()]
def run(f):
 p=Path(f).resolve()
 return subprocess.run([sys.executable,p.name],cwd=p.parent,check=True,capture_output=True,text=True).stdout
before=read('contact-ledger.csv')
run('ledger.py')
assert read('contact-ledger.csv')==before
c=list(csv.DictReader(before.splitlines()))
assert len(c)==284 and len({(e['k'],e['effective_n']) for e in c})==284
assert all(e['local_status_given_common_inputs']=='local-pass' for e in c)
assert all(int(e['tangent_d'])==int(e['effective_n'])-1 and Path(e['report']).is_file() for e in c)
assert Counter(int(e['k']) for e in c if e['selected']!='cap')==dict(zip(range(9,17),[25,28,31,34,35,34,33,32]))
assert len(run('trace-check.py').strip().splitlines())==20
for f in ('revision/knots.py','revision/strict.py','revision/check-table.py','replays/cap/independent-chi.py'):run(f)
print('284 distinct pairs, 32 removed by trace, 252 assigned, 36 corrected. Scalar and initial trace checks OK.')
d=Path('replays')
assert data(d/'outer34/final-summary.json')['completed_owned_queue_jobs']==29
assert data(d/'outer34/final-summary.json')['all_exit_codes_zero']
assert read(d/'outer56/V072-original-repeat.exit').strip()=='0'
assert [int(x.split()[-1]) for x in read(d/'outer56/V072-original-repeat.log').splitlines() if '] 0 []' in x]==[28896,24768,24768]
assert 'All 265 complete' in read(d/'outer56/completed-log-audit.out')
assert 'All 113 exclusion strips reconciled' in read(d/'outer7/final-reconciliation.current.out')
s=data(d/'outer/s097-final-status.json')
assert s['status']=='complete' and s['strips']==9 and s['initial_j_tests']==424560
strips=list(csv.DictReader(read(d/'chi8/strips.csv').splitlines()))
assert len(strips)==201 and len(list((d/'chi8').glob('*.ok')))==201
assert len({(x['routine'],x['index']) for x in strips})==201 and all(F(x['displayed_final_floor'])>F(1,100000) for x in strips)
for n in range(15,48):
 x=sorted((F(y['b_min']),F(y['b_max'])) for y in strips if int(y['n'])==n)
 assert all(r==t for (l,r),(t,u) in zip(x,x[1:]))
 assert x[-1][1]>=F('.38') or x[-1][1]**2*(n+1)>=4
print('Outer phase completion records OK. All 201 last-phase high-rank strips join.')
vals={r['certificate']:r for r in data(d/'tie15/completed-comparison.json')}
for name,count,leaves in [('V219',132,41181),('V222a',754,114137),('V222b',280,39895),('V225a',667,274002),('V225b',33,3109)]:
 r=vals[name]
 assert (r['rows'],r['leaves'])==(count,leaves) and r['region_leaf_depth_rows_identical'] and min(r['min_printed_A'],r['min_printed_sign'])>0
def size(t):
 if len(t)==1:return 1
 assert len(t)==3 and t[0] in (0,1)
 return size(t[1])+size(t[2])
for identifier,total in [('V207',54945),('V209',103710)]:
 home=d/'tie16'/(identifier+'-partitions')
 rows=log(home/'verified.jsonl')
 assert len(rows)==370 and sorted(r['index'] for r in rows)==list(range(370))
 for r in rows:
  j=r['index']; doc=json.loads(gzip.decompress((home/f'{j:03}.json.gz').read_bytes()))
  assert (doc['index'],doc['source'])==(j,identifier) and size(doc['tree'])==r['leaves'] and r['fallbacks']==0
  assert min(F(r['minimum_A_exact']),F(r['minimum_H_exact']))>F(1,100000)
 assert sum(r['leaves'] for r in rows)==total
s=data(d/'tie16/seal-results.out')
assert s['exceptional_rows']==2019 and s['exceptional_leaves']==353388
print('15/16 and 16/17 recorded trees and row counts OK. Both 370-row split trees decoded.')
k=d/'cap/large'
b=data(k/'final-verdicts.json')
for key,count in [('R202-low.out',167),('R202.out',99)]:
 rows=log(k/(key+'.replay.jsonl'))
 assert len(rows)==count and sorted(q['index'] for q in rows)==list(range(1,count+1))
 assert all(x['table']==key and x['exit']==0 and not x['stderr'] for x in rows)
 raw=[x.split() for x in read(k/key).splitlines() if x.strip()]
 for r in rows:
  i=r['index']-1
  assert raw[2*i]==r['args'] and raw[2*i+1][:5]==r['stdout'].split()[:5]
  flag,n,l,u,h=map(int,r['stdout'].split()[:5])
  assert flag==1 and n==2*(l+u)-1
 assert sum(int(r['stdout'].split()[1]) for r in rows)==b[key]['aggregate'][0]
for key in ['B197','B199']:
 rec=b[key+'-corrected-dual']
 assert rec['signs']==28 and rec['least_displayed_margin']>0
assert data(k/'projection-verdicts.json')['R292K.py']['rows']==32
assert data(d/'spectral/spatial/validation.json')['completed_validated']==list(range(36))
res=json.loads(run('replays/midhigh/large16/audit_completed.py'))
assert res['verdict']=='PASS' and res['remaining_invocations']==1465 and res['original_wedge_invocations']==104
print('R202 lists 167+99, R292K, 36 spatial jobs, dual repairs, original 104 and continuation 1465 logs OK.')
print('Selected records and index checked. This does not regenerate all signs or prove analytic hypotheses.')

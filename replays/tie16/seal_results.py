"""Validate completed tie16 receipts and create a closed status manifest.
This validates artifacts of completed exact runs; it does not replace their
mathematical sign replay with transcript checks.
"""
from pathlib import Path
from fractions import Fraction
import hashlib,json,gzip
p=Path(__file__).resolve().parent
expected={188:(4,978),189:(2,67),191:(9,2260),193:(30,10590),195:(80,16981),197:(105,17133),199:(203,34370),201:(252,38228),203:(252,29592),205:(342,44534)}
rows=[]
for n,(count,leaves) in expected.items():
 fn=f'V{n}-exact.replay.out';ls=(p/fn).read_text().splitlines()
 assert len(ls)==count,(n,len(ls));assert sum(int(l.split()[-4]) for l in ls)==leaves
 assert not (p/f'V{n}-exact.replay.err').read_text()
 rows.append({'script':f'V{n}-exact.py','rows':count,'leaves':leaves,'output':fn,'min_A_display':min(float(l.split()[-2]) for l in ls),'min_H_display':min(float(l.split()[-1]) for l in ls)})
for n,leaves in [(207,54945),(209,103710)]:
 directory=p/f'V{n}-partitions';certs=[json.loads(l) for l in (directory/'verified.jsonl').read_text().splitlines()]
 assert len(certs)==370 and sorted(c['index'] for c in certs)==list(range(370))
 assert sum(c['leaves'] for c in certs)==leaves
 assert all(c['fallbacks']==0 for c in certs)
 assert all(Fraction(c['minimum_A_exact'])>Fraction('.00001') and Fraction(c['minimum_H_exact'])>Fraction('.00001') for c in certs)
 proposal_hashes=[]
 for i in range(370):
  fn=directory/f'{i:03}.json.gz';data=fn.read_bytes();tree=json.loads(gzip.decompress(data))
  assert tree['source']==f'V{n}' and tree['index']==i
  # A finite binary subdivision tree covers its entire initial box, with
  # closed dyadic children. Exact sign validation happened during replay.
  stack=[tree['tree']];terminal=0
  while stack:
   node=stack.pop()
   if len(node)==1:terminal+=1;assert isinstance(node[0],list)
   else:assert len(node)==3 and node[0] in [0,1];stack.extend(node[1:])
  assert terminal==certs[i]['leaves'],(n,i,terminal,certs[i]['leaves'])
  proposal_hashes.append({'index':i,'sha256':hashlib.sha256(data).hexdigest()})
 (directory/'proposal-hashes.json').write_text(json.dumps(proposal_hashes,indent=2)+'\n')
 outfile=p/f'V{n}-partition-complete.out';ls=outfile.read_text().splitlines();assert len(ls)==370
 assert sum(int(l.split()[-4]) for l in ls)==leaves
 partial=(p/f'V{n}-exact.replay.out').read_text().splitlines();assert ls[:len(partial)]==partial
 minA=min(Fraction(c['minimum_A_exact']) for c in certs);minH=min(Fraction(c['minimum_H_exact']) for c in certs)
 rows.append({'script':'partition_replay.py','source':f'V{n}','rows':370,'leaves':leaves,'output':outfile.name,'minimum_A_exact':str(minA),'minimum_H_exact':str(minH),'fallbacks':0,'matches_direct_partial_rows':len(partial)})
 (p/f'V{n}-exact.passed').write_text(f'Complete exact split-tree verification: 370 rows, {leaves} leaves; zero fallback. See {outfile.name} and V{n}-partitions/verified.jsonl.\n')
frame=json.loads((p/'frame_checks.replay.out').read_text());assert frame['checks']==299;assert all(Fraction(v)>0 for _,v in frame['exact_positive_margins']);assert not (p/'frame_checks.replay.err').read_text()
central=json.loads((p/'central-summary.json').read_text());assert len(central)==11;assert all(Fraction(c['min_tail'])>0 for c in central)
status={'status':'COMPLETE_OWNED_AUDIT','effective_n_individual':[17,27],'k':16,'source_ref':'base-edition','central_and_tail':central,'exceptional':rows,'frame_exact_positive_gates':299,'large_n_assembly':'conditional on separately owned R294/T207 spatial and derivative packages and shared global/contact prerequisites','live_owned_jobs':False}
(p/'seal-status.json').write_text(json.dumps(status,indent=2)+'\n')
print(json.dumps({'status':status['status'],'exceptional_rows':sum(x['rows'] for x in rows),'exceptional_leaves':sum(x['leaves'] for x in rows),'V207_leaves':54945,'V209_leaves':103710,'frame_gates':299},indent=2))

"""Audit the frozen Linux prefix. Optional read-only check of the mixed-platform ledger."""
from collections import Counter
from pathlib import Path
from verify import digest,records,read,verify
import sys
if not __debug__:raise RuntimeError("do not use -O")

frozen=Path('linux-partial')
for path,h in {'build.jsonl':'d34fb2748374c9030e43bb255f4087e29c20974a816f7f6f2a65585b0d224d13',
   'receipts.jsonl':'b3c4b440ee14504cb3a774d24618b5d78b0ba9281856464dfed39573689d3f2a',
   'environment.json':'a20d202d244e1ea838288fc01f25ff44485781436c0a0ad05b92898e9ce9f246'}.items():
    assert digest(frozen/path)==h
verify(frozen,partial=True)
linux=records(frozen/'receipts.jsonl')
assert len(linux)==435 and len(records(frozen/'build.jsonl'))==23
assert read(frozen/'environment.json')['system']=='Linux'
def family(j):
    return 'R202-low' if j['id'].startswith('R202-low:') else j['program']
print('Linux only',sorted(Counter(map(family,linux)).items()))
covered={j['id'] for j in linux}
remaining=[j for j in read('inputs/jobs.json') if j['id'] not in covered]
print('Outside the Linux prefix',len(remaining),sorted(Counter(map(family,remaining)).items()))
if '--combined' in sys.argv or '--combined-partial' in sys.argv:
    host=Path('../host/results')
    assert read(host/'environment.json')['system']=='Darwin'
    assert read(frozen/'environment.json')['inputs']==read(host/'environment.json')['inputs']
    for path in ['build.jsonl','receipts.jsonl']:
        assert (host/path).read_bytes().startswith((frozen/path).read_bytes())
    build=records(host/'build.jsonl')[23:]
    binaries={(b['program'],b['binary']) for b in build}
    mac=records(host/'receipts.jsonl')[435:]
    for j in mac:
        assert (j['program'],j['binary']) in binaries
    print('Mac only',len(mac),sorted(Counter(map(family,mac)).items()))
    verify(host,partial=True)
    if '--combined' in sys.argv:
        assert not (host/'failures.jsonl').exists()
        assert {j['id'] for j in mac}=={j['id'] for j in remaining} and len(mac)==1422
        print('PASS complete ledger, 435 Linux plus 1422 Mac')

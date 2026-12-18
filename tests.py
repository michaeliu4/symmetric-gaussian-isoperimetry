"""Reproduce the audit of the supplied evidence. Does not rerun all proof programs."""
from pathlib import Path
import sys,subprocess,os,csv,collections,io
if not __debug__:raise RuntimeError('do not use optimized Python')
base=Path(__file__).resolve().parent
os.chdir(base)
extra=base/'release/checks'
def verify(folder,script,*args):
    cwd=extra/folder if folder else base
    x=subprocess.run([sys.executable,'-B',script,*args],cwd=cwd,capture_output=True)
    if x.returncode:
        print('ERROR',script,x.stdout[-420:],x.stderr[-680:],flush=True)
        raise SystemExit(1)
    print('PASS',folder,script,*args,flush=True)
verify('','replay-check.py')
verify('','direct-ten.py')
verify('','illustration.py')
source_map=subprocess.run([sys.executable,'-B',str(extra/'low/sources.py')],capture_output=True,check=True).stdout
assert source_map==(extra/'low/sources.csv').read_bytes()
print('PASS regenerated low-contact source map',flush=True)
rows=list(csv.DictReader(open('contact-ledger.csv')))
cells={(int(r['k']),int(r['effective_n'])):r for r in rows}
assert len(cells)==len(rows)==284
assert set(cells)=={(k,n) for k in range(9,17) for n in range(k+1,49)}
for (k,n),row in cells.items():
    assert (n>4*k-2)==(row['selected']=='cap')
assert cells[9,10]['selected']=='R143-shifted'
assert 'B237' not in {r['selected'] for r in rows}
print('PASS 284 contacts, with 32 excluded by the pressure and trace bounds')
for folder,script in [('allrank','verify'),('fresh-scalars','check'),('S051','check-radii'),('cap','cap_verify'),('low','tie'),('low','check_low'),('last','bridge'),('additional','verify'),('kernel-review','grid'),('kernel-review','audit')]:
    verify(folder,script+'.py')
verify('','release/checks/windows.py')
verify('cap','trace_verify.py',str(base/'src'))
verify('','release/checks/high/domains.py')
verify('split','sectors.py')
verify('affine','checkpoint.py',('--combined-partial' if '--partial' in sys.argv else '--combined'),'--sources')
print('PASS evidence checks. Consult CHECKS.md for scope and further programs.')

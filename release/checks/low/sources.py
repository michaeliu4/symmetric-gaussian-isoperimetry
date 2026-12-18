"""Emit a source map for the 153 contacts as CSV on stdout. No writes."""
from pathlib import Path
import csv, sys
if not __debug__:raise RuntimeError('Assertions required')
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[3]
def confirm(path):
    assert (root/path).is_file(),path
    return str(path)
def note(code):
    if code in ['V246','V246a']:return confirm(f'replays/earlylow/{code}.md')
    if code=='S80':return confirm('src/S091-LOEWNER-SCALAR-REDUCTION-FOR-ANGULAR-TENSOR.md')
    if code=='G270fix':return confirm('replays/earlyhigh/G270-reference-repair.md')
    if (root/'src'/(code+'.md')).is_file():return confirm(f'src/{code}.md')
    candidates=list((root/'src').glob(code+'-*.md'))
    if code in ('R140','R141','R143'):
        candidates=list((root/'replays'/'ten').glob(code+'-*.md'))
    assert len(candidates)==1,(code,candidates)
    return confirm(candidates[0].relative_to(root))
def programs(directory,names):
    return ' '.join(confirm('replays/'+directory+'/'+name+('' if name.endswith('.js') else '.py')) for name in names.split())
writer=csv.writer(sys.stdout,lineterminator='\n')
writer.writerow(['k','n','assembly','local proofs','principal programs','scope and corrections'])
assigned={}
def add(k,n,b,proofs,directory,files):
    first,*end=map(int,str(n).split('-'))
    for m in range(first,end[0]+1 if end else first+1):
        assert (k,m) not in assigned
        assigned[k,m]='B'+str(b)
    reports=[directory]
    if b in (246,243,241):reports.append('V238-early')
    if b in (239,240,244,245):reports.append('V238-middle')
    if b in (239,245):reports.append('shape')
    if b in (245,244,242,238,247):reports.append('spectral')
    writer.writerow([k,n,note('B'+str(b)),' '.join(note(t) for t in proofs.split()),
                     programs(directory,files),' '.join(confirm(f'reports/{r}.md') for r in reports)])
assigned[9,10]='R143-shifted'
writer.writerow([9,10,confirm('reports/direct-ten.md'),
    ' '.join(note(t) for t in 'S098T B067 S80 V071 R143'.split()),
    programs('ten','R143-exact-knot-interval-check.js B067-support-and-Mills-directed-check.js B067-angle-endpoint-directed-check.js R143-rank-ten-knot-directed-replay')+' '+confirm('direct-ten.py')+' '+confirm('release/checks/low/knot_ten.py'),
    'Unified section 12: shifted-mean R143 for both contact cases. S098T/B067 estimates extended under the stated weaker hypotheses; B237/S114 value bridge historical only.'])
for k in (9,10):
    add(k,'11-'+str(k+3),247,'S99z R333 R334 R335 R336 R337 T237 S99y V244 V246 V246a V247 V248 T239a T239','earlylow',
        'R333 R334 R335 R336 T237 S99o0 S99y S99ya-warm V247-warm V248 T239a-flint T239-flint independent-interfaces')
    add(k,k+4,246,'R328 R234 R332 G286 G287 R235 G288 R236','earlylow',
        'R332 G286-moments G286-decimal G287-moments G287-radial G287-decimal R235.js G288 R236-decimal independent-interfaces')
    add(k,k+5,243,'R328 S99w R331','earlylow','S99w.js S99w-decimal R331 independent-interfaces')
    add(k,k+6,241,'R328 S99u R329','earlylow','S99u R329 independent-interfaces')
    for n,b,p,f in [
        (k+7,236,'R326 S99o0 S99s R327','S99s R327'),
        (k+8,234,'R324 S99o0 S99q R325','S99q R325'),
        (k+9,233,'R322 G270fix S99o0 S99p R323','R322 S99p R323'),
        (k+10,231,'R320 G270fix S99o0 S99o R321','R320 S99o R321'),
        (k+11,230,'R318 S99n R319','R318 S99n R319'),
        (k+12,228,'R316 S99m G270fix R317','R316 R317'),
        ('22-23' if k==9 else '23',225,'R312 R313 S99l R315','R312 R315'),
        ('24-34' if k==9 else '24-38',223,'R312 R313 S99k R314','R312 R314')]:
        jobs=' '.join('original/'+a for a in f.split())+' feedback angular_exterior check_radial_logs'
        if 'G270fix' in p: jobs+=' g270_repair'
        if n in (k+7,k+8): jobs+=' moment_clocks actual_centers tails'
        add(k,n,b,p,'earlyhigh',jobs)
for k in (11,12):
    add(k,f'{k+1}-{k+3}',242,'T236 V244 S99v V245','midlow','S99v V245-exact v244_symbolic independent_checks')
    add(k,k+4,245,'T238 S99v V245a R231 G284 G285 R225 R233 R232','midlow','T238 S99v V245a-exact G285 R233-portable R232-portable independent_checks')
    add(k,f'{k+5}-24',244,'R231 G284 G285 R232','midlow','G285 R232-portable independent_checks')
    add(k,25,220,'R309 R310 S99i S99j R311a','midhigh','R309 independent_rows R311a')
    add(k,'26-42' if k==11 else '26-46',218,'R309 R310 S99i R311','midhigh','R309 S99i-independent-endpoints.js independent_rows R311')
add(13,'14-16',238,'G280 T235 S99t V243','mid13','G280 S99t V243-exact-flint-cached frame_coefficients independent')
add(13,17,239,'G281 R227 R229','mid13','G281 R229-portable independent')
add(13,'18-25',240,'G282 G283 R230','mid13','G282 R230-portable independent')
add(13,'26-48',217,'R219 R307 S99f S99h R308','midhigh','R219 S99h-independent-endpoints.js independent_rows R308')
ledger=csv.DictReader((root/'contact-ledger.csv').open())
assert len(assigned)==153
assert assigned=={(int(r['k']),int(r['effective_n'])):r['selected'] for r in ledger if int(r['k'])<=13 and r['selected']!='cap'}

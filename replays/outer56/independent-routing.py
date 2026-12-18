"""Independent AST-only row/range and coefficient audit; no imported checker code."""
import ast,json
from pathlib import Path
from fractions import Fraction as F
p=Path(__file__).resolve().parent
def rows(file,name='ROWS'):
    tree=ast.parse((p/file).read_text())
    return ast.literal_eval(next(x.value for x in tree.body if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id==name for t in x.targets)))
families={5:['S101-chi5-ranks-7-9-replay.py','G096-chi5-ranks-10-12-replay.py','G095-chi5-ranks-13-14-replay.py','G094-chi5-ranks-15-18-replay.py','G093-chi5-ranks-19-22-replay.py','G092-chi5-high-rank-replay.py'],6:['S105-chi6-ranks-8-9-replay.py','S106-chi6-ranks-10-12-replay.py','G102-chi6-ranks-13-14-complementary-replay.py','V073-chi6-rank-13-middle-replay.py','G102-chi6-ranks-15-16-replay.py','G102-chi6-ranks-17-18-replay.py','G102-chi6-ranks-19-20-replay.py','G100-chi6-ranks-21-23-replay.py','G099-chi6-ranks-24-29-replay.py','G098-chi6-ranks-30-34-replay.py']}
floors={5:'.43824 .42935 .42200 .41577 .41041 .40574 .40160 .39791 .39459 .39159 .38884 .38633 .38401 .38187 .37988 .37802 .37628 .37465 .37312 .37167 .37031 .36901',6:'.40151 .39422 .38805 .38274 .37811 .37402 .37037 .36709 .36411 .36140 .35891 .35662 .35450 .35254 .35070 .34898 .34737 .34586 .34443 .34308 .34180 .34059 .33944 .33834 .33729 .33630 .33534'}
for k,files in families.items():
    groups={};count=0
    for file in files:
        rr=rows(file);count+=len(rr)
        for row in rr:groups.setdefault(row[0],[]).append((F(str(row[1])),F(str(row[2])),file))
    ff=list(map(F,floors[k].split()));assert sorted(groups)==list(range(k+2,k+2+len(ff)))
    for n,lower in zip(sorted(groups),ff):
        rr=sorted(groups[n]);assert rr[0][0]<=lower
        for a,b in zip(rr,rr[1:]):assert a[1]>=b[0],(k,n,a,b)
        last=rr[-1][1];upper=F('.502') if k==5 else F('.44930')
        assert last>=upper or last*last*(n+1)>=4,(k,n,last)
    print('chi',k,'rows',count,'effective n',min(groups),max(groups),'exact pressure coverage passed')
for fn,s,scale in [('V070-chi5-rank-6-replay.py',F('2.5'),10**16),('V072-chi6-rank-7-replay.py',F('2.7'),10**17)]:
    rr=rows(fn,'rows');maxc=F(0);maxa=F(0)
    for cell,a,c in rr:
        maxc=max(maxc,max(abs(F(x,scale)) for x in c));maxa=max(maxa,max(abs(F(x,10**12)) for x in a[:-1]))
        assert 2<F(a[-1],10**12)<20
        assert 0<F(c[-1],scale)<1
        assert max(abs(F(x,scale)) for x in c)<4
        assert max(abs(F(x,10**12)) for x in a[:-1])<1
    print(fn,'rows',len(rr),'max radial coefficient',float(maxc),'max angular coefficient excluding lambda',float(maxa))
print('All row/range and knot coefficient assertions passed.')

from pathlib import Path
from fractions import Fraction as F
from math import comb,lcm
import ast,json,re
from fast96 import module,P,Bv,fastgrid

names=['G103-chi7-ranks-36-40-replay.py','G104-chi7-ranks-29-35-replay.py','G105-chi7-ranks-14-16-replay.py','G106A-chi7-replay.py','G106B-chi7-replay.py','G106C-chi7-replay.py']
expect=[5,28,9,22,19,15]; logs=Path('fast96.py.current.out').read_text().splitlines()
out=[]
for name,count in zip(names,expect):
 f=Path(name);g=module(f);rows=g['ROWS'];assert len(rows)==count
 hits=[l for l in logs if l.startswith('OK '+f.stem+' ')]
 assert [int(l.split()[2]) for l in hits]==list(range(count))
 for j,row in enumerate(rows):
  assert ast.literal_eval(Path('fast-'+f.stem+'-'+str(j)+'.ok').read_text())==row[:4]
 out.append({'source':name,'strips':count,'ranks':sorted(set(r[0] for r in rows))})

# Validate the accelerated transform against an independently written
# Bernstein formula for all basis polynomials, on a genuinely rational cell.
# B_fast[i] = binom(96,i)*q^96*B_i; the same factor occurs in the divisor.
g=module(Path(names[0]));lo,hi=F('2.13'),F('2.315');q=lcm(lo.denominator,hi.denominator)
for k in range(97):
 A=P([0]*k+[1]);actual=Bv((fastgrid(lo,hi),),A)
 for i,v in enumerate(actual):
  b=sum(F(comb(i,j),comb(96,j))*comb(k,j)*lo**(k-j)*(hi-lo)**j for j in range(min(i,k)+1))
  assert v==comb(96,i)*q**96*b,(k,i)
print('All 9409 Bernstein basis/ordinate identities verified exactly')

# Completed low-rank packets: strict matching of terminal groups and source rows.
for name,needle,count in [
 ('gmp-V074-chi7-rank-8-replay.py.current.out',' 0 [] False ',2),
 ('gmp-V076-chi7-rank-10-replay.py.current.out',' 0 [] False ',4),
 ('gmp-S094-chi7-ranks-11-13-replay.py.current.out',' 0 [] False ',7)]:
 lines=[l for l in Path(name).read_text().splitlines() if l.startswith('[') and needle in l]
 assert len(lines)==count
 assert not any('Traceback' in l for l in Path(name).read_text().splitlines())
 print(name,'complete strips',len(lines),'groups',sum(int(l.split()[-1]) for l in lines))
js=[json.loads(l) for l in Path('V075-chi7-rank-9-independent.js.current.out').read_text().splitlines()]
assert [(l[0],l[1],l[2]) for l in js]==[(i,a,b) for i in [0,1] for a,b in [(0,2),(3,8),(9,14)]]
assert all(l[3] and l[-1]==0 and l[-2]==[] for l in js)
assert sum(expect)+2+2+4+7==113
Path('final-coverage.json').write_text(json.dumps({'exclusion_strips':113,'higher_effective_ranks':[8,40],'winning_rank':7,'degree96':out,'bernstein_basis_checks':9409},indent=2)+'\n')
print('All 113 exclusion strips reconciled with sources and completed outputs')

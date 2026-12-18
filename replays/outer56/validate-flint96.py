from pathlib import Path
import math,contextlib,io,json
from flint_adapter import module,machinery,P,F,np
p=Path(__file__).resolve().parent
for D,name in [(64,'G092-chi5-high-rank-replay.py'),(96,'S101-chi5-ranks-7-9-replay.py')]:
    g=module(p/'originals'/name);mid,Bv=machinery(D)
    a,b=F('1.87'),F('2.5');m=(a+b)/2
    G=np.vstack([g['grid'](D,a,m),g['grid'](D,m,b)])
    u=math.lcm(*(math.comb(D,j) for j in range(D+1)))
    for coefficients in [[3,-7,0,2,1],[-4,1],list(range(-12,13))]:
        A=P(coefficients,37);old=G[:,:len(A.z)]@A.a[:len(A.z)];new=Bv(mid(a,b),A)
        assert all(old[i]*math.comb(D,i%(D+1))==new[i]*u for i in range(len(old)))
    print('degree',D,'all-index exact Bernstein scaling identity passed')
g=module(p/'originals/S101-chi5-ranks-7-9-replay.py');buff=io.StringIO()
with contextlib.redirect_stdout(buff):g['run']([g['ROWS'][0]])
out=buff.getvalue();(p/'S101-flint-first-row.out').write_text(out)
old=(p/'S101-chi5-ranks-7-9-replay.py.current.out').read_text().splitlines()
assert out.splitlines()==[next(x for x in old if x.startswith('price ')),next(x for x in old if x.startswith('7 '))]
(p/'flint96-validation.json').write_text(json.dumps({'exact_transform_D64_D96':True,'first_S101_price_and_angular_row_byte_identical':True})+'\n')
print('degree96 original price and angular row byte-identical')

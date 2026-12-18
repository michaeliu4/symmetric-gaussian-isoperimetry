"""Independent exact G113 pressure, support, and angular input preflight."""
import ast
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
here=Path(__file__).resolve().parent
def get(*names):
 return next(here.joinpath(n).read_text() for n in names if here.joinpath(n).exists())
def rows(t):
 return [l.split() for l in t.splitlines() if l.startswith('    ') and l.strip()[:1].isdigit()]
def exact(x):return Q(str(x))
s1,s2,s3=get("RANK-R121-123-CHI8-PROSPECTIVE-APERTURE.md","chi8-aperture.md","../barthe-h09-audit/chi8-aperture.md").split('\n### ')[1:4]
floor={int(n):(Q(b),Q(r)) for n,b,r in rows(s1)}
short=[(Q(r[0]),Q(r[1])) for r in rows(s2)]
short += [(Q(x),Q(y)) for x,y in [z.split() for z in '''0.3 2.71
0.305 2.67
0.31 2.63
0.315 2.6
0.32 2.56
0.325 2.52
0.33 2.48
0.335 2.44
0.34 2.41
0.345 2.37
0.35 2.33'''.splitlines()]]
caps={int(r[0]):[(b,Q(c)) for b,c in zip([Q(k,100) for k in range(29,39)],r[1:]) if c!='-'] for r in rows(s3) if len(r)==11}
a=defaultdict(list)
for r in rows("""    33 0.29832 0.0192 2.211
    33 0.3 0.01961 2.202
    33 0.31 0.02221 2.147
    33 0.32 0.0249 2.102
    33 0.33 0.02746 2.072
    33 0.34 0.0297 2.06"""):
 n,b,y,c=r;a[int(n)].append((Q(b),Q(c)))
def extract(code):
 mod=ast.parse(code)
 return ast.literal_eval(next(a.value for a in mod.body if isinstance(a,ast.Assign) and any(isinstance(n,ast.Name) and n.id=='ROWS' for n in a.targets)))
A=sorted(extract(get("G113A-chi8-rank-33-replay.py","g113A.py"))+extract(get("G113B-chi8-rank-33-replay.py","g113B.py")),key=lambda row:row[1])
by=defaultdict(list)
lim=list(map(Q,[597,Q('1.46'),Q('.24'),Q('5.56'),Q('.083'),Q('.050')]))
maxs=[Q(0)]*6
for n,b0,b1,h,et,c,zeta,la,an,coef,rad in A:
 b0,b1,h,c,la=map(exact,[b0,b1,h,c,la]); an=list(map(exact,an))
 assert b0<b1 and b0>=floor[n][0] and (n+1)>0
 assert h<=max(v for b,v in short if b>=b1)
 expected=min([x for b,x in caps[n] if b>=b1]+[x for b,x in a[n] if b<=b0])
 assert c==expected
 assert Q('2.05')<=h<=floor[n][1]<=Q('47.7')
 assert len(an)==33 and len(coef)==54
 assert max(map(abs,coef[:49]+coef[50:]))<=3*10**14 and 0<=coef[-5]<=4*10**14
 assert Q(1)<la/(la-1)<3
 assert abs(an[0])<Q('.668') and abs(an[1])<=Q('.046') and abs(an[-2])<=4 and abs(an[-1])<Q('.523')
 fields=[an[2:9],[Q(0)]+an[9:14],an[14:19],an[19:23],an[23:27],an[27:31]]
 s=Q('3.35')
 for i,p in enumerate(fields):
  val=sum(abs(v)*s**j for j,v in enumerate(p))
  der=sum(j*abs(v)*s**(j-1) for j,v in enumerate(p) if j)
  maxs[i]=max(maxs[i],val,der)
  assert val<=lim[i] and der<=lim[i]
 by[n].append((b0,b1)); print(n,float(b0),float(b1),'h',float(h),'C',float(c))
assert sorted(by)==[33] and len(A)==7
for n,rs in by.items():
 assert rs[0][0]==floor[n][0] and all(a[1]==b[0] for a,b in zip(rs,rs[1:]))
 assert (n+1)*rs[-1][1]**2>=4
print('max angular poly/derivative coefficient sums:',*[float(v) for v in maxs])
print('7 exact pressure/support/shape preflights passed')

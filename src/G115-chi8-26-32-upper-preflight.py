"""Independent exact G115 pressure, support, and angular input preflight."""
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
caps={int(r[0]):[(b,Q(c)) for b,c in zip([Q(k,100) for k in range(29,39)],r[1:]) if c!='-'] for r in rows(s3) if len(r)==11}
a=defaultdict(list)
for r in rows("""    26 0.30631 0.01745 2.372
    26 0.31 0.01819 2.354
    26 0.32 0.0204 2.303
    26 0.33 0.02288 2.251
    26 0.34 0.02566 2.2
    26 0.35 0.02866 2.153
    26 0.36 0.03173 2.114
    26 0.37 0.03468 2.088
    27 0.30499 0.01767 2.349
    27 0.31 0.01872 2.323
    27 0.32 0.02104 2.27
    27 0.33 0.02365 2.217
    27 0.34 0.02652 2.167
    27 0.35 0.02953 2.124
    27 0.36 0.03248 2.093
    27 0.37 0.03516 2.076
    28 0.30373 0.01789 2.325
    28 0.31 0.01927 2.292
    28 0.32 0.02171 2.237
    28 0.33 0.02443 2.185
    28 0.34 0.02734 2.138
    28 0.35 0.03027 2.101
    28 0.36 0.03301 2.078
    28 0.37 0.03541 2.07
    29 0.30254 0.01813 2.302
    29 0.31 0.01985 2.261
    29 0.32 0.02239 2.206
    29 0.33 0.02518 2.155
    29 0.34 0.02807 2.112
    29 0.35 0.03086 2.083
    29 0.36 0.03335 2.069
    30 0.30141 0.01839 2.279
    30 0.31 0.02044 2.23
    30 0.32 0.02307 2.176
    30 0.33 0.02589 2.128
    30 0.34 0.02869 2.092
    30 0.35 0.03127 2.071
    31 0.30033 0.01865 2.256
    31 0.31 0.02104 2.201
    31 0.32 0.02373 2.148
    31 0.33 0.02652 2.105
    31 0.34 0.02917 2.077
    31 0.35 0.03151 2.064
    32 0.29931 0.01892 2.233
    32 0.3 0.01909 2.229
    32 0.31 0.02163 2.173
    32 0.32 0.02435 2.123
    32 0.33 0.02704 2.087
    32 0.34 0.02951 2.066"""):
 n,b,y,c=r;a[int(n)].append((Q(b),Q(c)))
data=get("G115-chi8-26-32-upper-replay.py","g115.py")
mod=ast.parse(data)
A=ast.literal_eval(next(a.value for a in mod.body if isinstance(a,ast.Assign) and any(isinstance(n,ast.Name) and n.id=='ROWS' for n in a.targets)))
by=defaultdict(list)
lim=list(map(Q,[469,Q('1.25'),Q('.20'),Q('6.57'),Q('.060'),Q('.033')]))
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
 assert abs(an[0])<=1 and abs(an[1])<=Q('.04') and abs(an[-2])<=4 and abs(an[-1])<=Q('1.25')
 fields=[an[2:9],[Q(0)]+an[9:14],an[14:19],an[19:23],an[23:27],an[27:31]]
 s=Q('3.35')
 for i,p in enumerate(fields):
  val=sum(abs(v)*s**j for j,v in enumerate(p))
  der=sum(j*abs(v)*s**(j-1) for j,v in enumerate(p) if j)
  maxs[i]=max(maxs[i],val,der)
  assert val<=lim[i] and der<=lim[i]
 by[n].append((b0,b1)); print(n,float(b0),float(b1),'h',float(h),'C',float(c))
assert sorted(by)==list(range(26,33)) and len(A)==12
for n,rs in by.items():
 assert rs[0][0]==Q('.34') and all(a[1]==b[0] for a,b in zip(rs,rs[1:]))
 assert rs[-1][1]>=Q('.38') or (n+1)*rs[-1][1]**2>=4
print('max angular poly/derivative coefficient sums:',*[float(v) for v in maxs])
print('12 exact pressure/support/shape preflights passed')

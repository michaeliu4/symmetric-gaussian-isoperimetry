"""Independent exact G109 pressure, support, and angular input preflight."""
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
s1,s2,s3=get("RANK-R121-123-CHI8-PROSPECTIVE-APERTURE.md","chi8-aperture.md").split('\n### ')[1:4]
floor={int(n):(Q(b),Q(r)) for n,b,r in rows(s1)}
short=[(Q(r[0]),Q(r[1])) for r in rows(s2)]
caps={int(r[0]):[(b,Q(c)) for b,c in zip([Q(k,100) for k in range(29,39)],r[1:]) if c!='-'] for r in rows(s3) if len(r)==11}
a=defaultdict(list)
for r in rows("""    35 0.29649 0.01974 2.17
    35 0.3 0.02064 2.15
    35 0.31 0.02324 2.103
    35 0.32 0.02573 2.071
    35 0.33 0.02792 2.057
    36 0.29563 0.02001 2.15
    36 0.3 0.02112 2.127
    36 0.31 0.02367 2.085
    36 0.32 0.02601 2.061
    37 0.2948 0.02025 2.132
    37 0.3 0.02157 2.107
    37 0.31 0.02402 2.071
    37 0.32 0.02618 2.055
    38 0.29401 0.02048 2.116
    38 0.3 0.02197 2.089
    38 0.31 0.02428 2.061
    38 0.32 0.02626 2.052"""):
 n,b,y,c=r;a[int(n)].append((Q(b),Q(c)))
data=get("G109-chi8-ranks-35-38-replay.py","g109-author.py")
A=ast.literal_eval('['+data.split('\nROWS=[',1)[1].split(']\nrun(ROWS)',1)[0]+']')
by=defaultdict(list)
lim=list(map(Q,[634,Q('1.90'),Q('.28'),Q('6.50'),Q('.064'),Q('.036')]))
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
assert sorted(by)==list(range(35,39)) and len(A)==19
for n,rs in by.items():
 assert rs[0][0]==floor[n][0] and all(a[1]==b[0] for a,b in zip(rs,rs[1:]))
 assert (n+1)*rs[-1][1]**2>=4
print('max angular poly/derivative coefficient sums:',*[float(v) for v in maxs])
print('19 exact pressure/support/shape preflights passed')

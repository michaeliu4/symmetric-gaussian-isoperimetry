"""Independent exact V82 pressure, support, and angular input preflight."""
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
ext=defaultdict(list)
for b,h in [('.32','2.55'),('.325','2.52'),('.33','2.48'),('.335','2.44'),('.34','2.40'),('.345','2.37'),('.35','2.33'),('.36','2.25')]:
 ext[0].append((Q(b),Q(h)))
direct={(21,Q('.325')):Q('2.101'),(21,Q('.330')):Q('2.117'),(21,Q('.335')):Q('2.132'),(21,Q('.340')):Q('2.148'),(21,Q('.345')):Q('2.163'),(21,Q('.350')):Q('2.179'),(21,Q('.360')):Q('2.211'),(21,Q('.380')):Q('2.246')}
def read_rows(t):
 module=ast.parse(t)
 return ast.literal_eval(next(a.value for a in module.body if isinstance(a,ast.Assign) and any(isinstance(n,ast.Name) and n.id=='ROWS' for n in a.targets)))
A=read_rows(get("V82A-chi8-rank-21-replay.py","v82a.py"))
by=defaultdict(list)
thresholds=list(map(Q,['85','.51','.08','1.5','.031','.011','15','.14','.17','2.3','.051','.019']))
maxs=[Q(0)]*12
for n,b0,b1,h,et,c,zeta,la,an,coef,rad in A:
 b0,b1,h,c,la=map(exact,[b0,b1,h,c,la]);an=list(map(exact,an))
 assert b0<b1 and b0>=floor[n][0]
 cand=short+(ext[0] if n==21 and b0>=Q('.307') and floor[n][1]<=Q('32.8') else [])
 assert h<=max(v for b,v in cand if b>=b1)
 upper=direct.get((n,b1),min(x for b,x in caps[n] if b>=b1))
 assert c>=upper
 assert Q('2')<=h<=floor[n][1]<=Q('29.5')
 assert len(an)==33 and len(coef)==54
 assert max(map(abs,coef))<162*10**12 and Q(1,10)*10**14<=coef[-5]<=162*10**12
 assert 1<la/(la-1)<Q('1.30')
 assert abs(an[0])<Q('.57') and abs(an[1])<Q('.032') and abs(an[-2])<Q('.055') and abs(an[-1])<Q('.402')
 fields=[(an[2:9],0),([Q(0)]+an[9:14],0),(an[14:19],4),(an[19:23],3),(an[23:27],4),(an[27:31],6)]
 l=Q(2);cap=floor[n][1]
 while l<cap:
  r=min(l+Q(1,4),cap)
  z=max(abs(4*(x-Q('4.5'))/(x+4)) for x in (l,r))
  tau=Q('8.5')/(l+4);sprime=Q(34)/(l+4)**2
  vals=[];ders=[]
  for a,k in fields:
   v=sum(abs(c)*z**i for i,c in enumerate(a))
   d=sprime*sum(abs(c)*i*z**(i-1) for i,c in enumerate(a) if i)
   vals.append(v*tau**k)
   ders.append(d*tau**k+(k*v*tau**(k+1)/Q('8.5') if k else 0))
  maxs=[max(a,b) for a,b in zip(maxs,vals+ders)]
  l=r
 by[n].append((b0,b1))
 print(n,float(b0),float(b1),'h',float(h),'C',float(c))
assert sorted(by)==[21] and len(A)==10
for n,rs in by.items():
 assert rs[0][0]==floor[n][0] and all(a[1]==b[0] for a,b in zip(rs,rs[1:]))
 assert rs[-1][1]>=Q('.38')
print('values / derivatives:',*[float(v) for v in maxs])

assert all(p<q for p,q in zip(maxs,thresholds))
print('10 exact pressure/support/shape preflights passed')

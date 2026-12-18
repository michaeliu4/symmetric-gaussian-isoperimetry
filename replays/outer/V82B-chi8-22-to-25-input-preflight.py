"""Independent exact V82B pressure, support, and angular input preflight."""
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
ext=list((Q(x),Q(y)) for x,y in [('.315','2.59'),('.32','2.55'),('.325','2.52'),('.33','2.48'),('.335','2.44'),('.34','2.40'),('.345','2.37'),('.35','2.33'),('.355','2.29'),('.36','2.25'),('.365','2.21')])
tight=[(Q(x),Q(y)) for x,y in [('.3225','2.565'),('.325','2.546'),('.3275','2.519'),('.33','2.508'),('.3325','2.481')]]
UP=defaultdict(list)
for row in """22 3125 20660
22 3150 20730
22 3175 20801
22 3200 20871
22 3225 20941
22 3250 21011
22 3275 21080
22 3300 21150
22 3325 21220
22 3350 21289
22 3375 21359
22 3400 21428
22 3425 21498
22 3450 21567
22 3475 21636
22 3500 21705
22 3525 21774
22 3550 21843
22 3575 21912
22 3600 21981
22 3625 22050
22 3650 22119
22 3675 22188
22 3700 22256
22 3725 22325
22 3750 22394
22 3775 22462
22 3800 22531
23 3125 20689
23 3150 20759
23 3175 20829
23 3200 20899
23 3225 20969
23 3250 21038
23 3275 21108
23 3300 21177
23 3325 21247
23 3350 21316
23 3375 21385
23 3400 21454
23 3425 21523
23 3450 21592
23 3475 21661
23 3500 21730
23 3525 21799
23 3550 21868
23 3575 21937
23 3600 22005
23 3625 22074
23 3650 22142
23 3675 22211
23 3700 22279
23 3725 22348
23 3750 22416
23 3775 22484
23 3800 22553
24 3100 20647
24 3125 20717
24 3150 20786
24 3175 20856
24 3200 20925
24 3225 20995
24 3250 21064
24 3275 21133
24 3300 21203
24 3325 21272
24 3350 21341
24 3375 21410
24 3400 21479
24 3425 21548
24 3450 21616
24 3475 21685
24 3500 21754
24 3525 21822
24 3550 21891
24 3575 21959
24 3600 22028
24 3625 22096
24 3650 22164
24 3675 22233
24 3700 22301
24 3725 22369
24 3750 22437
24 3775 22505
24 3800 22573
25 3100 20673
25 3125 20742
25 3150 20812
25 3175 20881
25 3200 20950
25 3225 21019
25 3250 21088
25 3275 21157
25 3300 21226
25 3325 21295
25 3350 21364
25 3375 21433
25 3400 21501
25 3425 21570
25 3450 21639
25 3475 21707
25 3500 21776
25 3525 21844
25 3550 21912
25 3575 21981
25 3600 22049
25 3625 22117
25 3650 22185
25 3675 22253
25 3700 22321
25 3725 22389
25 3750 22457
25 3775 22525
25 3800 22593""".splitlines():
 n,b,c=map(int,row.split());UP[n].append((Q(b,10000),Q(c,10000)))
LOW=defaultdict(list)
for r in rows("""    22 0.31247 0.01675 2.466
    22 0.32 0.0181 2.434
    22 0.33 0.02007 2.391
    22 0.34 0.02228 2.346
    22 0.35 0.02477 2.299
    22 0.36 0.02756 2.251
    22 0.37 0.03064 2.205
    23 0.31078 0.0169 2.442
    23 0.32 0.01862 2.402
    23 0.33 0.02072 2.356
    23 0.34 0.02308 2.308
    23 0.35 0.02573 2.26
    23 0.36 0.02868 2.212
    23 0.37 0.03187 2.167
    24 0.3092 0.01707 2.419
    24 0.31 0.01722 2.415
    24 0.32 0.01918 2.369
    24 0.33 0.02141 2.321
    24 0.34 0.02391 2.271
    24 0.35 0.02672 2.221
    24 0.36 0.02978 2.175
    24 0.37 0.03299 2.134
    25 0.30771 0.01725 2.396
    25 0.31 0.01769 2.385
    25 0.32 0.01977 2.336
    25 0.33 0.02213 2.285
    25 0.34 0.02478 2.235
    25 0.35 0.0277 2.186
    25 0.36 0.03082 2.142
    25 0.37 0.03395 2.108"""):
 n,b,_,c=r;LOW[int(n)].append((Q(b),Q(c)))

def read_rows(t):
 module=ast.parse(t)
 return ast.literal_eval(next(a.value for a in module.body if isinstance(a,ast.Assign) and any(isinstance(n,ast.Name) and n.id=='ROWS' for n in a.targets)))
A=[]
for n in range(22,26):
 name='V82B' if n==22 else f'V82R{n}'
 a=read_rows(get(name+'-chi8-replay.py',f'r{n}-author.py'))
 assert all(r[0]==n for r in a)
 A.extend(a)
by=defaultdict(list)
thresholds=list(map(Q,['114','.64','.09','2.55','.048','.030','19','.15','.19','4.2','.091','.066']))
maxs=[Q(0)]*12
lowcount=0
for n,b0,b1,h,et,c,zeta,la,an,coef,rad in A:
 b0,b1,h,c,la=map(exact,[b0,b1,h,c,la]);an=list(map(exact,an))
 assert b0<b1 and b0>=floor[n][0] and floor[n][1]<=Q('32.8')
 cand=short+(ext if b0>=Q('.307') else [])+(tight if b0>=Q('.320') else [])
 assert h<=max(v for b,v in cand if b>=b1)
 if b0 >= {22:Q('.37'),23:Q('.36'),24:Q('.36'),25:Q('.35')}[n]:
  upper=min(x for b,x in LOW[n] if b<=b0);src='R123a'
  lowcount+=1
 else:
  upper=min(x for b,x in UP[n] if b>=b1);src='R130'
 assert c>=upper, (n,b0,b1,c,upper)
 assert Q('2')<=h<=floor[n][1]<=33
 assert len(an)==33 and len(coef)==54
 assert max(map(abs,coef))<=4*10**14 and Q(1,10)*10**14<=coef[-5]<=4*10**14
 assert 1<la/(la-1)<Q('1.32')
 assert abs(an[0])<Q('.59') and abs(an[1])<Q('.03') and abs(an[-2])<Q('.64') and abs(an[-1])<Q('.5')
 fields=[(an[2:9],0),([Q(0)]+an[9:14],0),(an[14:19],4),(an[19:23],3),(an[23:27],4),(an[27:31],6)]
 l=Q(2);cap=Q(33)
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
 print(n,float(b0),float(b1),'h',float(h),'C',float(c),src)
assert sorted(by)==list(range(22,26)) and len(A)==48 and lowcount==8
for n,rs in by.items():
 assert rs[0][0]==floor[n][0] and all(a[1]==b[0] for a,b in zip(rs,rs[1:]))
 assert rs[-1][1]>=Q('.38')
print('values / derivatives:',*[float(v) for v in maxs])
assert all(p<q for p,q in zip(maxs,thresholds))
print('48 exact pressure/support/shape preflights passed')

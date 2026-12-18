"""Independent exact G110 pressure, support, and angular input preflight."""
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
from math import comb
import sys
def extract(code):
 m=ast.parse(code)
 return ast.literal_eval(next(a.value for a in m.body if isinstance(a,ast.Assign) and any(isinstance(n,ast.Name) and n.id=='ROWS' for n in a.targets)))
def mul(p,q):
 t=[Q(0)]*(len(p)+len(q)-1)
 for i,a in enumerate(p):
  for j,b in enumerate(q):t[i+j]+=a*b
 return t
def muls(*ps):
 t=[Q(1)]
 for p in ps:t=mul(t,p)
 return t
def sc(p,k):return [k*v for v in p]
def add(p,q):
 t=[Q(0)]*max(len(p),len(q))
 for i,v in enumerate(p):t[i]+=v
 for i,v in enumerate(q):t[i]+=v
 return t
def sq(p): return mul(p,p)
def price_hinge(n,b0,b1,h,R,C):
 d=n-1;J=d+(R+b1)**2;L=(n+2)*b0/C
 A=L*(1-(C-2-b0/R)/2)
 cut=Q((10*(A-Q('.31'))).__floor__(),10)
 assert R**2>=d+b1*R and h>=R/3 and h>b1 and h<cut<A<=R and 2<=C<=3
 delta=[d+b1*(R+b1),-(R+b1)]
 p=add(muls([Q(0),Q(4)],sq([A,Q(-1)]),add(sq(delta),sc(sq([A,Q(-1)]),Q(2,3)*d))),
       sc(muls([cut,Q(-1)],sq([R,Q(-1)]),sq([R,Q(1)])),-Q('0.0026')*J*d))
 assert len(p)<=11
 mins=[]
 for t in range(8):
  l=h+(cut-h)*Q(t,8); width=(cut-h)/8
  q=[width**i*sum(p[j]*comb(j,i)*l**(j-i) for j in range(i,len(p))) for i in range(len(p))]
  bb=[sum(q[i]*Q(comb(k,i),comb(10,i)) for i in range(min(len(q)-1,k)+1)) for k in range(11)]
  mins.append(min(bb))
 assert min(mins)>0
 return cut,min(mins)
res=[]
for arg in (sys.argv[1:] or ['A']):
 try:s=get('G116'+arg+'-chi8-replay.py','g116'+arg.lower()+'.py')
 except StopIteration:s=get('G116'+arg+'-chi8-replay.py','g116'+arg.lower()+'-author.py')
 res.extend(extract(s))
res.sort(key=lambda t:(t[0],t[1]))
by=defaultdict(list);maxs=[Q(0)]*6
min_hinge=Q(10**20)
for n,b0,b1,h,et,c,zeta,la,an,coef,rr in res:
 b0,b1,h,c,la=map(exact,[b0,b1,h,c,la]); an=list(map(exact,an))
 assert 26<=n<=32 and Q('.297')<=b0<b1 and b0>=floor[n][0] and floor[n][1]<=Q('39.4')
 assert h<=max(v for b,v in short if b>=b1)
 expected=min([x for b,x in caps[n] if b>=b1]+[x for b,x in a[n] if b<=b0])
 assert c==expected
 assert Q('2.05')<=h<=floor[n][1]<=Q('47.7')
 assert len(an)==33 and len(coef)==54
 assert max(map(abs,coef))<=29*10**13 and 0<=coef[-5]<1716*10**11
 assert Q(1)<la/(la-1)<Q('1.365')
 assert abs(an[0])<Q('.605') and abs(an[1])<Q('.031') and abs(an[-2])<Q('.424') and abs(an[-1])<Q('.405')
 fields=[an[2:9],[Q(0)]+an[9:14],an[14:19],an[19:23],an[23:27],an[27:31]]
 s=Q('3.35')
 for i,p in enumerate(fields):
  val=sum(abs(v)*s**j for j,v in enumerate(p))
  der=sum(abs(v)*j*s**(j-1) for j,v in enumerate(p) if j)
  maxs[i]=max(maxs[i],val,der)
 cut,margin=price_hinge(n,b0,b1,h,exact(rr[1]),c)
 min_hinge=min(min_hinge,margin)
 print(n,float(b0),float(b1),'h',float(h),'C',float(c),'a0',float(cut))
 by[n].append((b0,b1))
for n,rows in by.items():
 assert rows[0][0]==floor[n][0] and all(a[1]==b[0] for a,b in zip(rows,rows[1:]))
 assert rows[-1][1]==Q('.34')
assert all(a<=Q(b) for a,b in zip(maxs,['360','1.22','.214','3.47','.037','.0073']))
print('angular values and derivatives:',*[float(x) for x in maxs])
print('strict hinge coefficient margin >',float(min_hinge))
print(len(res),'exact pressure/support/hinge preflights passed')

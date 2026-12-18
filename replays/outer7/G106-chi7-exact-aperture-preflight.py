"""Exact independent preflight of the 56 G106 strips."""
import ast
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
root=Path(__file__).resolve().parent
def get(*names):
 return next(root.joinpath(n).read_text() for n in names if root.joinpath(n).exists())
def records(s):
 return [l.split() for l in s.splitlines() if l[:4]=='    ' and l.strip()[:1].isdigit()]
def read_rows(s):
 return ast.literal_eval('['+s.split('\nROWS=[',1)[1].split(']\nrun(ROWS)',1)[0]+']')
a=get('R117-119-CHI7-SUPPORT-AND-CURVATURE-APERTURE.md','chi7-aperture.md')
sec1,sec2,sec3=a.split('\n## ')[1:]
tab123,tab123a=sec3.split('### R119a.')
tab1={int(n):(F(b),F(rad)) for n,b,rad in records(sec1)}
tab2=[(F(l[0]),F(l[1])) for l in records(sec2)]
tab3={int(r[0]):[(p,F(c)) for p,c in zip(map(F,['.31','.32','.33','.34','.35','.36','.37','.38','.39','.40','.41','.411']),r[1:]) if c!='-'] for r in records(tab123)}
tab4=defaultdict(list)
for n,b,y,c in records(tab123a):
 tab4[int(n)].append((F(b),F(c)))
by=defaultdict(list)
maxs=[F(0)]*12
def maxcost(a,b,ta,r,l):
 # |tau^k P| and its derivative on the cell [l,r].
 val=sum(abs(x)*b**i for i,x in enumerate(a))
 dt=(F(34)/(l+4)**2)*sum(abs(x)*i*b**(i-1) for i,x in enumerate(a) if i)
 return (val*ta**r,dt*ta**r+(r*val*ta**(r+1)/F('8.5') if r else 0))
for part in 'ABC':
 for n,b0,b1,h,e,c,z,la,an,inte,rr in read_rows(get(f'G106{part}-chi7-replay.py',f'geometry-G106{part}.py')):
  b0,b1,h,c=map(lambda x:F(str(x)),[b0,b1,h,c])
  assert b0<b1 and b0>=tab1[n][0]
  assert h<=max(ht for bt,ht in tab2 if bt>=b1)
  assert c>=min([ct for bt,ct in tab3[n] if bt>=b1]+[ct for bt,ct in tab4[n] if bt<=b0])
  assert len(an)==33 and len(inte)==54
  an=list(map(lambda x:F(str(x)),an)); cw,cl=an[:2]; cz,al=an[-2:]
  th=F(inte[-5],10**14);w1=F(inte[-2],10**14)
  assert F('.1')<=th<=F('1.8') and 0<=w1<F('.0033')
  assert abs(cw)<F('.59') and abs(cl)<F('.028') and abs(al)<F('.56') and abs(cz)<F('.85')
  assert 1<F(str(la))/(F(str(la))-1)<F('1.32')
  assert max(map(abs,inte))<=290000000000000
  fields=[(an[2:9],0),([F(0)]+an[9:14],0),(an[14:19],4),(an[19:23],3),(an[23:27],4),(an[27:31],6)]
  l=F('1.95'); cap=tab1[n][1]
  while l<cap:
   r=min(l+F(1,4),cap)
   ss=max(abs(4*(x-F('4.5'))/(x+4)) for x in (l,r))
   tau=F('8.5')/(l+4)
   vals=[maxcost(p,ss,tau,k,l) for p,k in fields]
   maxs=[max(a,v) for a,v in zip(maxs,[x[0] for x in vals]+[x[1] for x in vals])]
   l=r
  by[n].append((b0,b1))
assert sorted(by)==[15,*range(17,29)]
for n,r in sorted(by.items()):
 assert r[0][0]==tab1[n][0] and all(a[1]==b[0] for a,b in zip(r,r[1:]))
 assert r[-1][1]>=F('.41034') or (n+1)*r[-1][1]**2>=4
 print(n,len(r),float(r[0][0]),float(r[-1][1]))
print('angular value and derivative bounds:',*[float(x) for x in maxs])
assert all(g<F(h) for g,h in zip(maxs,['117','.70','.12','2.82','.056','.05','22','.18','.25','4.6','.11','.11']))
assert sum(map(len,by.values()))==56
print('56 exact pressure/support/range/sensitivity preflights passed')

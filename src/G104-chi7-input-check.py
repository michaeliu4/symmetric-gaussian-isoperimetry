import ast
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
def read_rows(path):
 s=Path(path).read_text().split("\nROWS=[",1)[1].split("]\nrun(ROWS)",1)[0]
 return ast.literal_eval('['+s+']')
def rows(s):
 return [l.split() for l in s.splitlines() if l[:4]=='    ' and l[4:5].isdigit()]
a=Path('R117-119-CHI7-SUPPORT-AND-CURVATURE-APERTURE.md').read_text()
parts=[x.split('### R119a.')[0] if i==3 else x for i,x in enumerate(a.split('\n## ')[1:])]
assert len(parts)==3
part119,part119a=parts[2].split('### R119a.')
tab1={int(n):(F(b),F(rad)) for n,b,rad in rows(parts[0])}
tab2=[(F(line[0]),F(line[1])) for line in rows(parts[1])]
tab3={int(r[0]):[(p,F(c)) for p,c in zip(map(F,['.31','.32','.33','.34','.35','.36','.37','.38','.39','.40','.41','.411']),r[1:]) if c!='-'] for r in rows(part119)}
tab4=defaultdict(list)
for n,b,y,c in rows(part119a):tab4[int(n)].append((F(b),F(c)))
by=defaultdict(list)
for n,b0,b1,h,e,c,z,la,an,inte,rr in read_rows('G104-chi7-ranks-29-35-replay.py'):
 b0,b1,h,c=map(lambda x:F(str(x)),[b0,b1,h,c])
 assert b0<b1 and b0>=tab1[n][0]
 assert h<=max(ht for bt,ht in tab2 if bt>=b1)
 assert c>=min([ct for bt,ct in tab3[n] if bt>=b1]+[ct for bt,ct in tab4[n] if bt<=b0])
 an=list(map(lambda x:F(str(x)),an))
 ax,bx,*poly,c0,alpha=an
 # |r*s'| <= 17/8, |s'|<1, |s|<13/4 on all rows.
 assert 34/(h+4)**2<1 and max(abs(4*(r-F('4.5'))/(r+4)) for r in (h,tab1[n][1]))<F('3.25')
 S=F('3.25')
 norm=lambda ls:sum(abs(x)*S**i for i,x in enumerate(ls))
 deriv=lambda ls:sum(abs(x)*i*S**(i-1) for i,x in enumerate(ls) if i)
 assert norm(poly[:7])<179 and F(17,8)*deriv(poly[:7])<550
 assert norm([0]+poly[7:12])<F('.32') and deriv([0]+poly[7:12])<F('.39')
 assert norm(poly[12:17])<F('.026') and deriv(poly[12:17])<F('.021')
 assert abs(ax)<F('.694') and abs(bx)<F('.031')
 assert F('.1')<=F(inte[-5],10**14)<F('1.55')
 assert 1<F(str(la))/(F(str(la))-1)<F('1.47')
 assert max(map(abs,inte))<=290000000000000
 by[n].append((b0,b1))
for n,r in by.items():
 assert r[0][0]==tab1[n][0] and all(x[1]==y[0] for x,y in zip(r,r[1:])) and r[-1][1]**2*(n+1)>4
 print(n,len(r),r[0][0],r[-1][1],tab1[n][1])
assert sum(map(len,by.values()))==28
print('28 exact pressure, support, curvature-cap, range and angular coefficient bounds passed')

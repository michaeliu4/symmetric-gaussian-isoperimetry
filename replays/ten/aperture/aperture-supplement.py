"""Independent completion of scalar interfaces omitted by the five main reconstructions.
Loads definitions only; does not rerun their assertions or queues.
"""
from pathlib import Path
import ast,json,re
from fractions import Fraction as F
from math import factorial
s=Path('independent_apertures.py').read_text();exec(s.split('floors3=')[0].replace('T=10**42','T=10**25')) # outward quantile brackets of width 1e-25 suffice for this supplement
# Two tight knots and the exact j3 perimeter cap used in G076.
aL=F('.617634846697150');aH=F('.617634846697153')
cL=F('.646213726671988');cH=F('.646213726671990')
pos(j(3,aL)-j(4,aL));pos(j(4,aH)-j(3,aH))
pos(j(2,cL)-j(3,cL));pos(j(3,cH)-j(2,cH))
pos(I('.528617')-j(3,aL));pos(I('.85588')-j(3,aL)/I(aL));pos(j(3,cH)/I(cH)-I('.789'));pos(I('.697')-pressure(3,cH))
pos(pressure(4,aL)-I('.57659'));pos(I('.577')-pressure(4,aH));pos(I('.895753')-j(4,'.60058488')/I('.60058488'))
print('tight knots, G076 P cap, V061 floor and S081/G084 branch inputs PASS',flush=True)
for k,cs,anchor,ref in [(3,'.666 .646 .632 .620 .611 .603 .597',cL,'1.441564'),(4,'.55675 .54222 .53095 .52186 .51432 .50794 .50243 .49761 .49335 .48954 .48611 .48301',aL,'1.38249004')]:
 gaps=[];hh=haz(k,anchor)
 for n,b in enumerate(cs.split(),k+1):
  aa=ahaz(n,b);pos(I(ref)-aa);pos(hh-aa);gaps.append(hh.lo-aa.hi)
 print('upper-knot floors',k,len(cs.split()),'minimum strict gap',min(gaps)/S,flush=True)
for b,p in [('.6063','.85588'),('.625','.84177'),('.65','.82311'),('.697','.78861')]:
 r=(I(b)+(I(b)**2+8).sqrt())/2;rho,m=at(3,r);pos(I(p)-rho/m)
 pos(I('1.66')-(1+2/(r*r)));pos(I('.46')-4/(r**3+2*r))
 if b=='.697':pos(rho/m-I('.788'))
assert (F('.6063')+F('.788'))*(F('.6063')+2*F('.788')-F('.46'))>F('1.66')
print('S081 convex majorant endpoints and positive second derivative lower bound PASS',flush=True)
# General Cauchy/tail bounds supporting G076 polynomial substitutions.
for n,U,L,w,v in [(15,'3.87','16.2',F(5721183,10**8),F(1177763,10**8)),(16,'4.10','16.6',F(6697963,10**8),F(1070596,10**8))]:
 U,L=F(U),F(L);y=I(n).sqrt();rho,_=at(n,y);pos(I('2.3')-y*rho)
 pos(I('.041')-I('7.5')**4*at(n,'7.5')[0]);assert 1+w*(U-L)>0
 assert F('7.5')**2-(n-1)-F('.5')*F('7.5')>0
 assert v*F('.041')<F('.0006')
rem=F(130)*F(1,4)**15/F(3,4);rounding=F(130)*F('2e-10')/F(3,4)
assert rem+rounding<F('1e-6')
print('G076 maximum, tail and total Taylor reserve PASS',float(rem+rounding),flush=True)
# Match each frozen long-support row to its actual source table, not only locators.
text=Path('support-all-strict.js').read_text();rows=json.loads(text.split('const rows=')[1].split(';\nfor(let')[0]);locs=json.loads(Path('support-all-locators.json').read_text())
outer=Path('../../outer34');nums=lambda s:re.findall(r'(?<![A-Za-z_])(?:\d+\.\d+|\.\d+|\d+)',s)
used={}
for index,(row,(name,label)) in enumerate(zip(rows,locs)):
 source=(outer/name).read_text(); candidates=[]
 for line in source.splitlines():
  if not re.match(r'\|\d+\|',line):continue
  ns=nums(line)
  if len(ns)==17 and [F(z) for z in ns[1:]]==[F(str(z)) for z in row]:candidates.append(line)
 assert candidates,(index,name,row)
 used[index]=name
assert len(rows)==44
assert F('2.245')*F('2.837')-F('5.5185')>0
print('all 44 long-support rows match source tables; low-U R081 monotonicity PASS',flush=True)

# One-sided source interfaces sent by outer34 after the first reconstruction.
for mass,rows in [('.638',[(5,'.620'),(6,'.606'),(7,'.594')]),('.630',[(5,'.5955'),(6,'.5809'),(7,'.5695')]),('.6176348',[(6,'.542'),(7,'.5309')]),('.628',[(4,'.609'),(5,'.589')])]:
 h=haz(3,mass)
 for n,b in rows:pos(h-ahaz(n,b))
 print('additional pressure floors at',mass,'PASS',flush=True)
for mass,upper in [('.630','.646'),('.638','.671'),('.646214','.697')]:pos(I(upper)-pressure(3,mass))
print('additional chi3 pressure ceilings PASS',flush=True)

import os, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'outer56' / 'vendor'))
os.environ['SYMPY_GROUND_TYPES']='gmpy'
"""New short-support checks, using outer1's exact G070 triangle engine.
S081/S086 and S082 use G070; S084 f=z formula reconstructed explicitly below.
"""
from g070_engine import R,x,v,q,rectmin,univariates,triangle
from fractions import Fraction as F
from pathlib import Path
from math import prod
import re
src=Path('../../../src')
def check_uni(R0,A,H):
 u=univariates(R0,A,H)
 tests=[u[0]-1,u[1]-q('.72'),u[2]-q('.88'),q('.024')-u[3],q('.17')-u[4],q('.17')+u[4],q('.26')-u[5]]
 for p in tests:
  for l,h in [(0,F(1,2)),(F(1,2),1)]:assert rectmin(p,l,h,0,1,11,0)>=0
 return u
# Three rows of S081 at the four actual convex majorant endpoints.
lines=['4131638 2137856 3809599 7624295 -51666128 90864011 -99000000 64257360 -17412763 8986 -8986 1890381 212520 -4710083','4103592 1939176 -207537 25362413 -75823203 99000000 -88826348 52407390 -13100247 34145 -34145 0 5708288 -10232455','4023116 1882585 -261481 24709405 -74691576 99000000 -88517683 51246864 -12407444 53071 -53071 0 5318723 -9696209']
bps=[('.6063','.85588'),('.625','.84177'),('.65','.82311'),('.697','.78861')]
for i,line in enumerate(lines):
 co=[q(z)/10**7 for z in line.split()];A,H=co[:9],co[9:];R0=q('1.65');uu=check_uni(R0,A,H)
 # h>=0 follows from strict prefix quotient; zero at t=0,1 retained.
 hm=rectmin(uu[6],0,1,0,1,8,0);assert hm>0
 vals=[]
 for b,p in bps[i:i+2]:
  pp,pm=triangle(R0,A,H,q(b),q(p))
  for l,h in [(0,F(1,2)),(F(1,2),1)]:
   for lv,hv in [(0,F('.94')),(F('.94'),1)]:vals.append(rectmin(pp,l,h,lv,hv,11,13))
   vals.append(rectmin(pm,l,h,0,1,11,21))
 assert min(vals)>0
 print('S081 angular row',i+1,'PASS h',float(hm),'triangles',float(min(vals)),flush=True)
cross=(q('.48')+q('.789'))*q('1.65')-q('1.34')*(q('.26')+q('.17')*(q('1.65')+q('.697')))-q('.024')*100
assert cross*cross<4*q('.88')*q('.72')
print('S081 unfavorable-sector determinant PASS',float(4*q('.88')*q('.72')-cross*cross),flush=True)
# All eight S082 physical-normal rows, with increased Gaussian majorant 7/5.
text=(src/'S082-BALL-ARC-SHORT-SUPPORT-USING-PHYSICAL-NORMAL-RANGE.md').read_text()
rows=[line.split() for line in text.splitlines() if re.match(r'^    0\.',line)]
assert len(rows)==8
for i,line in enumerate(rows):
 b,R0=map(q,line[:2]);A=[q(z)/10**7 for z in line[2:]];H=[];uu=univariates(R0,A,H)
 for p in [uu[0]-1,uu[1]-q('.72'),uu[2]-q('.88')]:
  for l,h in [(0,F(1,2)),(F(1,2),1)]:assert rectmin(p,l,h,0,1,11,0)>=0
 pp,pm=triangle(R0,A,H,b,q('.85588'),F(7,5));vals=[]
 for l,h in [(0,F(1,2)),(F(1,2),1)]:
  for lv,hv in [(0,F('.94')),(F('.94'),1)]:vals.append(rectmin(pp,l,h,lv,hv,11,13))
  vals.append(rectmin(pm,l,h,0,1,11,21))
 assert min(vals)>0
 print('S082 row',i+1,'PASS',float(min(vals)),flush=True)
# Exact f=z normal Jacobi signed trial in S084, both pressure endpoints/signs.
text=(src/'S084-MODERATE-PRESSURE-BALL-ARC-SUPPORT.md').read_text();rows=[line.split() for line in text.splitlines() if re.match(r'^    0\.',line)];assert len(rows)==6
for i,line in enumerate(rows):
 bmax,R0=map(q,line[:2]);A=[q(z)/10**10 for z in line[2:12]];H=[q(z)/10**10 for z in line[12:]];H=H+[-sum(H)];mins=[]
 hpos=sum(sum(H[:j+1])*x**j for j in range(5))
 for a in range(4):assert rectmin(hpos,F(a,4),F(a+1,4),0,1,14,0)>F('.0000011')
 for b in (q('.50'),bmax):
  for sign,p,curv,fac in [(1,q('.85588'),0,q('1.27')),(-1,q('.785'),150,q(1))]:
   M=sum((R0*R0*x)**j/prod(range(1,2*j+2,2)) for j in range(10))+fac*(R0*R0*x)**10/prod(range(1,22,2))
   pp=R0*R0+v*v-sign*R0*v*(b+p*M)
   for j,aa in enumerate(A,1):pp+=aa*(x**j*(R0*R0-sign*R0*b*v+(2*j+1)*v*v)-(2*j+1)*x**(j-1))
   for j,hh in enumerate(H,1):pp+=hh*(sign*v*(2*j+1)*2*j*x**(j-1)*(1-x*v*v)/(R0*R0)+x**j*(sign*v*(curv-2*j-1)+(2*j+1)*b*v*v/R0))
   dd={}
   for (a,c),z in pp.items():
    assert 2*a+2-c>=0;key=(a,2*a+2-c);dd[key]=dd.get(key,0)+z
   pm=R.from_dict(dd)
   for a in range(4):
    for l,h in [(0,F('.70')),(F('.70'),F('.92')),(F('.92'),1)]:
     mins.extend([rectmin(pp,F(a,4),F(a+1,4),l,h,14,9),rectmin(pm,F(a,4),F(a+1,4),l,h,14,24)])
 assert min(mins)>0
 print('S084 row',i+1,'PASS',float(min(mins)),flush=True)
# R092 all-rank supports: replay triangles plus the a/s,a' sign hypotheses.
text=(src/'R092-CHI4-RANK-INDEPENDENT-SHORT-SUPPORTS.md').read_text();rows=[line.split() for line in text.splitlines() if re.match(r'^    0\.',line)];assert len(rows)==8
for i,line in enumerate(rows):
 b,R0=map(q,line[:2]);A=[q(z)/10**8 for z in line[2:]]
 au=1+sum(a*x**j for j,a in enumerate(A,1));ap=1+sum((2*j+1)*a*x**j for j,a in enumerate(A,1))
 M=sum((R0*R0*x)**j/prod(range(1,2*j+2,2)) for j in range(10))+q('1.5')*(R0*R0*x)**10/prod(range(1,22,2))
 pp=R0*R0+v*v-R0*v*(b+q('.895753')*M)
 for j,aa in enumerate(A,1):pp+=aa*(x**j*(R0*R0-R0*b*v+(2*j+1)*v*v)-(2*j+1)*x**(j-1))
 dd={}
 for(a,c),z in pp.items():
  assert 2*a+2-c>=0;key=(a,2*a+2-c);dd[key]=dd.get(key,0)+z
 pm=R.from_dict(dd);mins=[]
 for a in range(8):
  lo,hi=F(a,8),F(a+1,8)
  for uu in (au-1,ap-1):assert rectmin(uu,lo,hi,0,1,14,0)>=0
  for l,h in [(0,F('.60')),(F('.60'),F('.80')),(F('.80'),F('.93')),(F('.93'),1)]:mins.extend([rectmin(pp,lo,hi,l,h,14,9),rectmin(pm,lo,hi,l,h,14,24)])
 assert min(mins)>0
 print('R092 row',i+1,'PASS',float(min(mins)),flush=True)
# R089 only first two rows are needed by T094; test all four displayed rows.
text=Path('R089-SHORT-POLES-ON-THE-BALL-ARC-SHOULDER.md').read_text();rows=[line.split() for line in text.splitlines() if re.match(r'^    0\.',line)];assert len(rows)==4
for i,line in enumerate(rows):
 pmax,bmax,R0=map(q,line[:3]);A=[q(z)/10**8 for z in line[3:]];mins=[]
 for b in (q('.50'),bmax):
  for sign,p0,fac in [(1,pmax,q('1.27')),(-1,q('.785'),q(1))]:
   M=sum((R0*R0*x)**j/prod(range(1,2*j+2,2)) for j in range(10))+fac*(R0*R0*x)**10/prod(range(1,22,2))
   pp=R0*R0+v*v-sign*R0*v*(b+p0*M)
   for j,aa in enumerate(A,1):pp+=aa*(x**j*(R0*R0-sign*R0*b*v+(2*j+1)*v*v)-(2*j+1)*x**(j-1))
   dd={}
   for(a,c),z in pp.items():
    assert 2*a+2-c>=0;key=(a,2*a+2-c);dd[key]=dd.get(key,0)+z
   pm=R.from_dict(dd)
   for a in range(8):
    for l,h in [(0,F('.60')),(F('.60'),F('.80')),(F('.80'),F('.93')),(F('.93'),1)]:mins.extend([rectmin(pp,F(a,8),F(a+1,8),l,h,14,9),rectmin(pm,F(a,8),F(a+1,8),l,h,14,24)])
 assert min(mins)>0
 print('R089 row',i+1,'PASS',float(min(mins)),flush=True)

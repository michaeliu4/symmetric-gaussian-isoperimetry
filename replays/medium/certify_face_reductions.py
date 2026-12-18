"""Independently check terminal affine/concavity/alpha reductions using exact polynomial rings.
The formulas are transcribed in the archived replay functions; only their face
substitutions are replaced by independent variables. Positivity via QQ Bernstein.
"""
from pathlib import Path
from fractions import Fraction as F
from sympy.polys.rings import ring
from sympy import QQ
from math import comb
from itertools import product
R,Z,RR,AA,LL=ring('z,rr,aa,ll',QQ)
root=Path(__file__).parent

def bc(poly,caps):
 deg=[poly.degree(g) for g in R.gens]
 deg=[max(0,d) for d in deg]
 dims=[range(d+1) for d in deg];out=[]
 for ii in product(*dims):
  c=QQ.zero
  for exp,val in poly.items():
   if all(e<=i for e,i in zip(exp,ii)):
    v=val
    for e,i,n,cap in zip(exp,ii,deg,caps):v*=QQ(comb(i,e),comb(n,e))*QQ(F(cap).numerator,F(cap).denominator)**e
    c+=v
  out.append(c)
 return min(out),len(out),deg
for name in ['G305','G308','G309','G310']:
 txt=(root/(name+'-replay.py')).read_text().split('def check(')[0]
 # Eliminate only original face substitution lines; the analytic price formulas are untouched.
 lines=[]
 for line in txt.splitlines():
  stripped=line.strip()
  if stripped.startswith('r=') or stripped.startswith('if i>=2:r='):
   indent=line[:len(line)-len(line.lstrip())]
   lines.append(indent+'r=rr')
  else:lines.append(line)
 ns={'rr':RR};exec('\n'.join(lines),ns);f=ns['poly']
 if name=='G305':
  vals=[('low',f(Z,1,0,AA,LL)),('high',f(Z,0,0,AA,LL))];caps=['.45','.141','.129','.29']
 elif name=='G308':vals=[('full',f(Z,0,AA,LL))];caps=['.49','.147','.147','.31']
 elif name=='G309':vals=[('full',f(Z,2,AA,LL))];caps=['.47','.152','.152','.306']
 else:vals=[('preliminary',f(Z,0,0,LL)),('final',f(Z,2,0,LL))];caps=['.26','.05','0','.306']
 for label,p in vals:
  assert not p.diff(LL).diff(LL),(name,'lambda not affine')
  for tag,test in [('concave-r',-p.diff(RR).diff(RR))]+([('concave-alpha',-p.diff(AA).diff(AA))] if name=='G305' else ([('increasing-alpha',p.diff(AA))] if name in ['G308','G309'] else [])):
   low,count,deg=bc(test,caps)
   print(name,label,tag,'Bernstein min',float(low),'coefficients',count,'degrees',deg,flush=True)
   assert low>=0,(name,label,tag,low)
print('All required affine and separate face reductions passed on the printed padded rectangles.')

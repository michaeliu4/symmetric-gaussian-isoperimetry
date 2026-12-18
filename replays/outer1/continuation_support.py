"""Independent exact long-pole box checks for disk continuations, n=4..8."""
from pathlib import Path
from fractions import Fraction
import re,json
exec(Path('independent_support.py').read_text().split('for tag,bs')[0])
rows=[]
for fn in ['R079-LOWER-DISK-ARC-LONG-POLE-BOUNDS.md','R080-LOWER-ARC-RANK-FOUR-FIVE-SIX-SEVEN-SUPPORT.md','R081-SUPPLEMENTARY-POLAR-RADIUS-BOUNDS.md','R082-RANK-FOUR-LONG-SUPPORT-TO-06665.md','R083-LOW-PRESSURE-RANKS-FIVE-TO-SEVEN-SUPPORT.md']:
 for ln in Path(fn).read_text().splitlines():
  if re.match(r'^\|\d+\|\d',ln):
   nums=re.findall(r'(?<![a-zA-Z])(?:\d*\.\d+|\d+)',ln);idx=int(nums.pop(0));assert len(nums)==16,(fn,ln,nums)
   rows.append((fn[:4]+'-'+str(idx),list(map(q,nums))))
manual=[
('R075-I',[4,'.75','.80','5.4','.109','2.573','1.748','2.178','1.74','.25','.215','.145','.13','.12','.67','.5']),
('R075-II',[4,'.80','.848',5,'.142','2.502','1.918','2.208','1.8','.22','.238','.162','.137','.128','.57','.5']),
('R077-1',[5,'.73','.77',6,'.119','2.44','2.094','2.422',2,'.29','.189','.108','.130','.127','.57','.58']),
('R077-2',[5,'.77','.817','5.1','.153','2.371','2.273','2.45','2.06','.22','.230','.140','.141','.146','.44','.58']),
('R077-3',[6,'.707','.756','6.5','.126','2.332','2.425','2.646','2.2','.30','.172','.114','.123','.129','.59','.58']),
('R082-1a',[4,'.6665','.692','7.4','.073','2.674','1.495','2.113','1.59','.36','.148','.098','.100','.080','.857','.30']),
('R082-extra',[4,'.70','.71','6.6','.085','2.637','1.592','2.124','1.62','.32','.169','.110','.11','.09','.829','.30'])]
rows.extend((tag,list(map(q,nums))) for tag,nums in manual)
out=[]
f=lambda z:z*z/(1+2*z)
for tag,row in rows:
 n,b0,b1,L,y0,B,ul,uh,c,v,eta,lam,a1,a2,a3,cut=row;n=int(n);d=n-1
 y=y0-x;pol=(2+y-n*d*y*y)**2-(3-2*d*y)**2*(y*y+4*y*(1-y)/(b0*b0))
 cv=min(pol.values());assert cv>0,(tag,'cov',float(cv))
 bc=2/(1-d*f(y0)-f(1-d*y0));assert bc<B,(tag,'Bcap',str(bc),str(B))
 assert (n+2)*b0/B>ul and uh*uh-b1*uh-d>0,(tag,'U bracket')
 assert eta<1/(L-b0)
 ell=L-eta;k=c-eta;assert k/ell>1/(1+(L-b0)**2),(tag,'rolling')
 U=x;pv=(2*d+U*U)*(v-(U-c)**2)-d*U*U+d*b1*U+U*U*(U-b1)**2
 uplow=ul
 if tag=='R081-3':
  assert coeffmin(v-((B-2)*U*U-b0*U)/2-(U-c)**2,ul,'2.925',2)>0
  uplow=q('2.925')
 err=max(q(0),q(Fraction(d,2))-uplow*(uplow-b1))**2
 vm=min(bern(pv.compose(x,uplow+(uh-uplow)*x),4));assert vm>err,(tag,'variance',float(vm),float(err))
 pp=[]
 for b in [b0,b1]:
  r0=b/B;pp.append(poles(b,r0-lam*v,2*r0,a1,a2,a3,lam,ell,k,cut,'1.6'))
 out.append({'tag':tag,'n':n,'b0':str(b0),'b1':str(b1),'L':str(L),'cov_min':float(cv),'variance_margin':float(vm-err),'pole_min':min(z for rr in pp for z in rr)})
 print(out[-1],flush=True)
for n,b0,y0,L,B in [(7,'.704','.135','7.7',None),(7,'.676','.121','8.14',None),(7,'.646','.099','9','2.326')]:
 b0,y0,L=map(q,(b0,y0,L));y=y0-x;d=n-1
 pp=(2+y-n*d*y*y)**2-(3-2*d*y)**2*(y*y+4*y*(1-y)/(b0*b0));assert min(pp.values())>0
 assert q(n+1)/y0<L*L
 if B:assert 2/(1-d*f(y0)-f(1-d*y0))<q(B)
 print('rank7 simple',str(b0),float(min(pp.values())),flush=True)
Path('continuation-support-results.json').write_text(json.dumps(out,indent=2))
print('ALL LONG-POLE BOXES PASS',len(out),flush=True)

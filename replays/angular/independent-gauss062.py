"""Independent pointwise Gauss cost cK+P>=0 at c=.62, all tangent ranks."""
from pathlib import Path
import json
s=Path(__file__).with_name('independent-angular.py').read_text().split('rows=')[0]
# Set the angular gradient-square coefficient to zero, retaining all Gauss terms.
s=s.replace('9*p','0*p').replace('9*xx','0*xx').replace('9*yy','0*yy')
exec(s)
polys=make_minors('.62','1')
cert=[]
for index,poly in enumerate(polys):
 # Adaptively subdivide only u; transport probability keeps its whole [0,1].
 stack=[(R(0),R(1),0)];cells=[]
 while stack:
  lo,hi,depth=stack.pop();v=bern(poly,lo,hi,R(0))
  if v>0:cells.append({'interval':[str(lo),str(hi)],'lower':str(v),'decimal':float(v)})
  else:
   assert depth<12,(index,str(lo),str(hi),float(v))
   mid=(lo+hi)/2;stack.extend([(lo,mid,depth+1),(mid,hi,depth+1)])
 cert.append({'minor':index+1,'degrees':list(poly.degree_list()),'cells':cells})
 print(index+1,len(cells),min(z['decimal'] for z in cells),flush=True)
Path(__file__).with_suffix('.json').write_text(json.dumps(cert,indent=2))
print('ALL EXACT GAUSS-ONLY COEFFICIENTS POSITIVE')

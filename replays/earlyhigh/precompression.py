from fractions import Fraction as Q
import json
from pathlib import Path
P=Path(__file__).parent;res=[]
def check(name,margin):
 assert margin>0,(name,float(margin));res.append({'name':name,'margin':str(margin),'decimal':float(margin)})
for k,d,l,p,Y,lo,hi,mc in [(9,18,'.3349','.341','.9763','.842','.901','1.65'),(10,19,'.3176','.3229','.9785','.849','.948','1.73')]:
 l,p,Y,lo,hi,mc=map(Q,[l,p,Y,lo,hi,mc])
 for K,j,ceiling in [(Q('3.39'),Q('.45'),Q('.583')),(Q('2.36'),Q('.38'),Q('.495'))]:
  top=(2/l**2+K*Y)/(d+2+K);h=top if K>3 else hi
  H=lambda y:2*y-l*l*y*((2+K)*y-K*Y)
  f=lambda y:Q('.567')*(H(y)-1+p*p*y)+j*K*(Y-y)
  df=lambda y:Q('.567')*(2-l*l*(2*(2+K)*y-K*Y)+p*p)-j*K
  ctr=[f(lo),f(lo)+(h-lo)*df(lo)/2,f(h)]
  for i,x in enumerate(ctr):check(f'R320/{k}/{K}/T-{i}',ceiling-x)
  if K>3:check(f'R320/{k}/moment',mc-H(top));check(f'R320/{k}/a',Q('.304')-l*top)
  else:check(f'R320/{k}/y-upper',hi-top)
check('R322/quadratic-discriminant',4*Q('2.231644')*Q('.006272')-Q('.21882')**2)
check('common/angular-affine-majorant',4*Q('.36')*Q('1.59')*Q('.438')-1)
(P/'logs/precompression.json').write_text(json.dumps(res,indent=2));print(len(res),'checks pass')

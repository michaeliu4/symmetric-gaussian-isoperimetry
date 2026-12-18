"""Exact remaining scalar gates identified in final outer3/4 coverage audit.
Loads definitions only; no prior complete replay is rerun.
"""
from pathlib import Path
from fractions import Fraction as F
from math import comb,isqrt
import re,json
p=Path(__file__).resolve().parent;src=p.parent.parent/'src'
s=(p/'independent_apertures.py').read_text();exec(s[:s.index("floors3=")],globals());exec(s[s.index('class P(tuple):'):s.index('z=P([0,1]);mins=[]')],globals())
x=P([0,1]);a=lambda y:y*y/(1+2*y)
def gate(n,b,y,R,U=None):
 n=int(n);b,y,R=map(F,[b,y,R]);d=n-1;z=y-x
 pol=(2+z-n*d*z*z)**2-(3-2*d*z)**2*(z*z+4*z*(1-z)/(b*b))
 assert min(pol)>0
 assert R*R*y>n+1
 C=2/(1-d*a(y)-a(1-d*y))
 if U is not None:assert (n+2)*b/C>F(U)
 return [float(min(pol)),float(R*R*y-(n+1)),float(C)]
out=[]
for file,ncols in [('G085-CHI4-CONTACT-EXCLUSION-RANKS-17-22.md',8),('G087-CHI4-CONTACT-EXCLUSION-RANK-SIXTEEN-AND-RANK-FIFTEEN-SHOULDERS.md',7)]:
 rows=[]
 for line in (src/file).read_text().splitlines():
  if re.match(r'^\|\d+\|',line):
   cols=line.strip('|').split('|');assert len(cols)==ncols
   n,b0,b1,h,R,*tail=cols
   if ncols==8:bs,y,U=tail
   else:bs=b0;y,U=tail
   out.append([file,int(n),b0,gate(n,bs,y,R,U)]);rows.append(cols)
 assert len(rows)==(11 if ncols==8 else 13)
print('G085/G087 covariance/U/radius gates PASS',len(out))
for n,b,y,R,C in [(7,'.646','.099','9','2.326'),(14,'.489','.06','16',None)]:
 g=gate(n,b,y,R)
 if C is not None:assert F(C)>2/(1-(n-1)*a(F(y))-a(1-(n-1)*F(y)))
 print('isolated covariance gate PASS',n,b,g)
# R094 adverse-sector proof needs its own preliminary L<18.4 at n16,b>=.44.
n=16;d=15;b=F('.44');L=F('18.4');z=x;y=z*z/L**2;B=3-(z-b)**2/d;II=1+2*y
pol=b*b*II*(II-B*y)-y*(1-y)*B**2;root=F(isqrt(17*10**24)+1,10**12);mins=[]
for i in range(18):
 lo,hi=max(b,F(i,4)),min(root,F(i+1,4))
 if lo<hi:mins.extend(bern(pol,lo,hi,12))
assert min(mins)>F('.00097');print('R094 preliminary n16 radius PASS',float(min(mins)))
# S095 convex pressure majorant endpoints (r=sphere radius at pressure b).
for bs,lo,hi in [('.52132','.8957500','.8957501'),('.577','.8555849','.8555850')]:
 b=I(bs);r=(b+(b*b+12).sqrt())/2;rho,cdf=at(4,r);ratio=rho/cdf
 pos(ratio-I(lo));pos(I(hi)-ratio)
 line=I('.895753')-I('.72')*(b-I('.52132'));pos(line-ratio)
 print('S095 ratio endpoint PASS',bs,ratio.view())
# Source lower bounds suffice for convexity expression and adverse q floor.
assert F('.855')*(F('.52132')+2*F('.855')-F('.44'))+F('.52132')*(F('.52132')+2*F('.855')-F('.44'))>F('1.75')
assert F('1.46')**2/15>F('.14') and (F('18.4')-F('.44'))**2<324
print('S095 convexity lower bound and R094 adverse-curvature bounds PASS')
(p/'final-interfaces.json').write_text(json.dumps(out,indent=2))

import os, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'outer56' / 'vendor'))
os.environ['SYMPY_GROUND_TYPES']='gmpy'
"""Independent reconstruction of the S081/S086 unconditional short-support gates.
Uses outer1's general exact Bernstein helper, with this note's own rows.
"""
from independent_radial import x,q,bern
from math import prod
rows=[['.6063','1.59',1459594,346197,-116283,79506,-19505,'.0039'],['.59','1.67',1490831,310464,-41366,40208,-10464,'.0028'],['.58','1.71',1544300,173300,121200,-26280,0,'.0057'],['.57','1.75',1544300,173300,121200,-26280,0,'.0179'],['.56','1.8',1515313,315581,-8940,20612,-5162,'.0101'],['.55','1.84',1500566,338501,-22163,25334,-5403,'.0157'],['.54','1.88',1497931,341650,-15734,22378,-4641,'.0235'],['.53','1.9',1479087,325284,2545,15667,-3641,'.002']]
for b,h,*coeff,eps in rows+[['.6063','1.58',1421198,334975,-106520,81666,-20678,'.00435'],['.697','1.58',1421198,334975,-106520,81666,-20678,'.0512']]:
 P=1+sum(q(c)*x**(j+1)/10**7 for j,c in enumerate(coeff));Q=P+2*x*P.diff(x);D=P-(Q-1).quo(x)
 M=sum(x**j/prod(range(1,2*j+2,2)) for j in range(7))+q('1.3')*x**7/prod(range(1,16,2))
 pstar=q('.78861') if b=='.697' else q('.85588');pol=4*Q*D-(q(b)*P+pstar*M)**2;h2=q(h)**2;mins=[]
 for l,w in [(0,h2/2),(h2/2,h2)]:
  for name,f,bd in [('P',P,1),('Q',Q,1),('D',D,q('.56') if h=='1.58' else q('.53'))]:
   v=min(bern(f.compose(x,l+(w-l)*x),5));assert v>=bd,(name,b,h,float(v))
  m=min(bern(pol.compose(x,l+(w-l)*x),14));assert m>q(eps),(b,h,float(m),eps);mins.append(float(m))
 print('S081 unconditional',b,h,'PASS',mins,flush=True)

import os, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'outer56' / 'vendor'))
os.environ['SYMPY_GROUND_TYPES']='gmpy'
"""Independent exact reconstruction of both G076 signed transport polynomials."""
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from fractions import Fraction as F
from math import factorial
Rx,x=ring('x',QQ)
def q(v):
 a=F(str(v));return QQ(a.numerator,a.denominator)
N=64;T=[[factorial(i)//factorial(i-j)*factorial(N-j) for j in range(i+1)] for i in range(N+1)]
def bern(p):
 assert p.degree()<=N
 den,a=p.clear_denoms();v=[int(a.get((j,),0)) for j in range(N+1)]
 return [sum(v[j]*c for j,c in enumerate(row)) for row in T]
rows=[(15,'.486','.500','.06168','3.87','16.2',[29310794,44113360,-52296681,-24630368,48097566,2866929,-19693617,2881636,2872975,-773063,5721183,1177763],[26183830846252,941165215539959,2126748965391939,671492639817457,42280517764158,641841817661]),(16,'.483','.486','.06184','4.10','16.6',[27118708,51377232,-50828284,-35958578,51215263,8457162,-22628304,2336815,3478809,-874892,6697963,1070596],[13748346233561,741266546645093,2233384511209551,881451740169968,66600704904767,1179541777470])]
for n,b0,b1,ystar,U,R,co,seeds in rows:
 b0,b1,ystar,U,R=map(q,[b0,b1,ystar,U,R]);h=q('1.9');C=q('.528617');d=n-1
 y=ystar-x;quart=(2+y-n*d*y*y)**2-(3-2*d*y)**2*(y*y+4*y*(1-y)/(b0*b0));assert all(v>0 for v in quart.values())
 assert R*R*ystar>n+1
 a=lambda s:s*s/(1+2*s)
 assert (n+2)*b0*(1-d*a(ystar)-a(1-d*ystar))/2>U
 co=[QQ(c,10**8) for c in co];w,v=co[-2:];count=0
 cells=[('1.9','2.5',2,1),('2.5','3.05',3,1),('3.05','3.5',3,2),('3.5','4.5',4,2),('4.5','5.5',5,2),('5.5','6.5',6,2),('6.5','7.5',7,1),('7.5','10',0,1),('10','13',0,2),('13',R,0,2)]
 for l,r1,y,kind in cells:
  l,r1=map(q,[l,r1]);r=l+(r1-l)*x;t=r*r;D=(r+4)/4;J=D**10
  M=sum(c*(r-q('4.5'))**i*D**(9-i) for i,c in enumerate(co[:10]));Y0=D*M;Y1=D*M.diff(x)/(r1-l)-QQ(9,4)*M
  if y:
   aa=[QQ(seeds[y-2],10**15)]
   for i in range(14):aa.append(((n-y*y-i)*aa[-1]-(2*y*aa[-2] if i>=1 else 0)-(aa[-3] if i>=2 else 0))/(y*(i+1)))
   P=sum(a*(r-y)**i for i,a in enumerate(aa));es=[P-q('.000001'),P+q('.000001')];eps=QQ(0)
  else:es=[Rx.zero];eps=q('.0006')
  for ell in es:
   for b in (b0,b1):
    A0=(t-n)*Y0+r*Y1+v*b*t*J*ell
    Z=C*J+b*Y0+J*ell*(w+v*(t-d+4*b))
    C0=Y0-r*Y1+J*(ell*(1+w*U*b/b0+4*v*(t-d))-eps)
    pols=[h*h*A0-h*t*Z+t*C0,A0-r*Z+C0,2*h*A0-r*(r+h)*Z+2*r*C0] if kind==1 else [A0,4*A0*C0-t*Z*Z]
    for pol in pols:
     vals=bern(pol);assert min(vals)>0,(n,l,r1,b,kind);count+=len(vals)
 print('G076',n,'PASS exact Bernstein signs',count,flush=True)

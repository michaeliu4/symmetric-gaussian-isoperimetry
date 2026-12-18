"""Independent outward integer intervals for scalar anchors. No numerical library.
Machin arctangent bounds give pi; alternating Taylor bounds give chi CDFs.
"""
from pathlib import Path
exec(Path('independent_g073.py').read_text().split("s=Path('../../src/G073")[0])
from math import isqrt,factorial

def sqr(a):
 a=I(a);assert a.lo>=0
 return I.raw(isqrt(a.lo*S),isqrt(a.hi*S)+1)
def ataninv(n,N=90):
 z=Fraction(1,n);ss=sum(((-1)**j*z**(2*j+1)/ (2*j+1) for j in range(N+1)),Fraction())
 tt=(-1)**(N+1)*z**(2*N+3)/(2*N+3)
 return I(min(ss,ss+tt),max(ss,ss+tt))
pi=16*ataninv(5)-4*ataninv(239);c=sqr(2/pi)
def expneg(z,N=260):
 z=I(z);term=I(1);v=I(1)
 for j in range(1,N+1):term=term*(-z)/j;v=v+term
 tail=term*(-z)/(N+1)
 assert z.hi<(N+2)*S
 return I.raw(v.lo+min(0,tail.lo),v.hi+max(0,tail.hi))
def alpha(n):
 a=c if n%2 else I(1)
 for j in range(3 if n%2 else 4,n+1,2):a=a/(j-2)
 return a
def chi(n,r):
 r=I(r);al=alpha(n);z=r*r/2;term=I(1);v=term/n
 for j in range(1,261):term=term*(-z)/j;v=v+term/(n+2*j)
 tail=term*(-z)/261/(n+522)
 mass=al*r**n*I.raw(v.lo+min(0,tail.lo),v.hi+max(0,tail.hi));rho=al*r**(n-1)*expneg(z)
 return mass,rho

def pressure_r(n,b):
 b=I(b);return (b+sqr(b*b+4*(n-1)))/2
def A(n,b):
 r=pressure_r(n,b);f,rho=chi(n,r);return rho/(1-f)
def show(label,v):print(label,repr(v),flush=True)
for r,sgn in [('1.804492794994589507840',1),('1.804492794994589507841',-1)]:
 f,rho=chi(3,r);haz=rho/(1-f);res=expneg(haz*haz/2)-(1-f)
 assert res.lo>0 if sgn==1 else res.hi<0
 show('knot residual '+r,res);show('knot F3',f);show('knot rho3',rho)
for n,b,cap in [(3,1,'1.6521'),(3,'.913','1.59012'),(3,'.932','1.60352'),(4,'.848','1.56480'),(5,str(Fraction(0)),'99')]:
 if cap=='99':continue
 a=A(n,b);assert a.hi<I(cap).lo;show(f'A{n}({b})',a)
for n,b,cap in [(4,'.6665','1.44150'),(5,'.646','1.44112'),(6,'.632','1.441565'),(7,'.620','1.44118'),(8,'.611','1.44134'),(9,'.603','1.44113'),(10,'.597','1.44148')]:
 a=A(n,b);assert a.hi<I(cap).lo;show(f'floor n{n} b{b}',a)
for n in [4,5,8,10,11]:
 a=A(n,2/sqr(n+1));show(f'edge n{n}',a)
 if n==11:assert a.hi<I('1.435').lo
for x0,sgn in [('1.049953',1),('1.04996',-1)]:
 f,rho=chi(1,x0);haz=rho/(1-f);res=1-f-expneg(haz*haz/2)
 assert res.lo>0 if sgn==1 else res.hi<0
 show('slab switch residual '+x0,res);show('slab mass',f)
print('anchors PASS',flush=True)
def cost(n,b):
 b=I(b);r=pressure_r(n,b);f,rho=chi(n,r);return rho+b*(f-I('.5'))
for b,lower in [('.95','.00307'),('.932','.00288'),('.913','.00268'),('.896','.0024882')]:
 v=cost(3,b)-cost(2,b);assert v.lo>I(lower).hi;show('rank3 pressure gap '+b,v)
v=cost(4,'.848')-cost(2,'.848');assert v.lo>I('.00384').hi;show('rank4 pressure gap .848',v)
for u in ['2.091','2.15','2.215']:
 u=I(u);v=(I('.433')*u*u-I('.848')*u)/2 if u.hi<=I('2.15').hi else I('.27')*(3-I('.5945')*u*u)
 z=I('.010')*(3-I('.5945')*u*u)+I('.050')*v+I('.060')*(u-I('2.12'))**2
 assert z.hi<I('.00706').lo;show('T072 moment endpoint',z)
for D,V in [('0','0'),(str(Fraction('0.00525')/Fraction('.027')),'0'),('0',str(Fraction('.00525')/Fraction('.035')))]:
 D,V=I(D),I(V);z=I('.03')*D*D+I('.02268')*D+I('.016')*V;assert z.hi<I('.00558').lo;show('S056 budget vertex',z)
f3,rho3=chi(3,'1.9275');f1,rho1=chi(1,'1.04994')
for b in ['.877','.896']:
 z=rho3-rho1+I(b)*(f3-f1);assert z.lo>I('.00262').hi;show('S056 fixed radial trial '+b,z)
print('extended anchors PASS',flush=True)
for rr in ['1.804492794994589507840','1.804492794994589507841']:
 ff,rh=chi(3,rr)
 assert ff.lo>I('.646213726671989377').hi and ff.hi<I('.646213726671989379').lo
 assert rh.lo>I('.510007742681526466').hi and rh.hi<I('.510007742681526468').lo
u=I('2.15');z=I('.0235')*(3-I('.5945')*u*u)+I('.060')*(u-I('2.12'))**2
assert z.hi<I('.00706').lo;show('T072 upper expression at 2.15',z)
print('G073 input intervals explicitly enclosed; all T072 branch endpoints passed',flush=True)
import re
source=Path('../../src/S078-RANK-THREE-DISK-ARC-0712-TO-078.md').read_text()
count=0
for line in source.splitlines():
 if re.match(r'    0\.7\d+  ',line):
  row=line.split();b0,b1,delta=row[0],row[1],row[3]
  for b,upper in zip([b0,b1],row[6:]):
   zz=cost(2,I(b)+I(delta));assert zz.hi<(I(upper)/10**9).lo
   count+=1
for b,upper in [('.78','.624232'),('.896','.644748')]:assert cost(2,b).hi<I(upper).lo
for y,gg,ff in [('1.5','.2590351913','.4778328105'),('2','.1079819330','.7385358701'),('3','.0088636968','.9707091135'),('4','.0002676605','.9988660157')]:
 f,rho=chi(3,y);g=c*expneg(I(y)*I(y)/2)
 for zz in [f-I(ff),g-I(gg)]:assert max(abs(zz.lo),abs(zz.hi))<I('6e-11').lo
print('S078 B2 upper bounds:',count,'; S066 costs and all Taylor centers PASS',flush=True)

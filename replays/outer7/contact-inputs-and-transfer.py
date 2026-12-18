"""Exact consumer/input and coefficient-envelope checks for phase seven."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from math import factorial,prod,isqrt
import ast,json
def rows_of(name,var='rows'):
 t=ast.parse(Path(name).read_text())
 return next(ast.literal_eval(n.value) for n in t.body if isinstance(n,ast.Assign) and any(isinstance(a,ast.Name) and a.id==var for a in n.targets))
def q(x):return F(str(x))
def lines(s):return [l.split() for l in s.splitlines() if l.startswith('    ') and l.strip()[:1].isdigit()]
s=Path('R117-119-CHI7-SUPPORT-AND-CURVATURE-APERTURE.md').read_text()
s1,s2,s3=s.split('\n## ')[1:];s3,s4=s3.split('### R119a.')
caps={int(n):(q(b),q(r)) for n,b,r in lines(s1)}
support=[(q(v[0]),q(v[1])) for v in lines(s2)]
price={int(v[0]):[(p,q(c)) for p,c in zip(map(q,['.31','.32','.33','.34','.35','.36','.37','.38','.39','.40','.41','.411']),v[1:]) if c!='-'] for v in lines(s3)}
lower=defaultdict(list)
for n,b,y,c in lines(s4):lower[int(n)].append((q(b),q(c)))
by=defaultdict(list);total=0
for fn in ['G103-chi7-ranks-36-40-replay.py','G104-chi7-ranks-29-35-replay.py','G105-chi7-ranks-14-16-replay.py','G106A-chi7-replay.py','G106B-chi7-replay.py','G106C-chi7-replay.py']:
 for row in rows_of(fn,'ROWS'):
  n,b0,b1,h,e,c,*_=row;b0,b1,h,c=map(q,[b0,b1,h,c]);total+=1
  assert h<=max(v for b,v in support if b>=b1)
  assert c>=min([v for b,v in price[n] if b>=b1]+[v for b,v in lower[n] if b<=b0])
  by[n].append((b0,b1))
for n,ar in by.items():
 ar.sort();assert ar[0][0]==caps[n][0]
 assert all(a[1]==b[0] for a,b in zip(ar,ar[1:]))
 assert ar[-1][1]>=q('.41034') or (n+1)*ar[-1][1]**2>=4
assert total==98 and sorted(by)==list(range(14,41))

low=[]
for row in rows_of('V076-chi7-rank-10-replay.py'):low.append((10,row))
low+=rows_of('S094-chi7-ranks-11-13-replay.py')
by=defaultdict(list)
for n,row in low:
 (b0,h,b1,om0,bx),a,c=row;b0,h,b1,om0=map(q,[b0,h,b1,om0])
 assert h<=max(v for b,v in support if b>=b1)
 assert q(bx[0])>=min(v for b,v in price[n] if b>=b1)
 assert om0<=q('.29')*max(0,b0-q('.38867'))
 by[n].append((b0,b1))
for n,ar in by.items():
 assert ar[0][0]==caps[n][0] and ar[-1][1]==q('.41034')
 assert all(a[1]==b[0] for a,b in zip(ar,ar[1:]))
v75=json.loads(Path('V075-chi7-rank-9-independent.js').read_text().split('const data=',1)[1].split(';',1)[0])
assert [r[0][:4] for r in v75]==[[.37266,2.05,.395,0],[.395,1.96,.41034,.00183]]
v74=rows_of('V074-chi7-rank-8-replay.py')
assert [r[0] for r in v74]==[[0,2.05,.4,0],[.4,1.96,.41034,.00328]]
print('All 113 pressure/support consumers reconciled; exact knot first lower endpoint separately certified')

# Coefficient majorants in the knot and neighboring packets. Every entry is
# rational; estimates also hold on the cited complex polydisks for V074.
def norm(a,s):return sum(abs(x)*s**i for i,x in enumerate(a))
for fn,rows,S,E,SP,W,limits in [
 ('V074',v74,q('2.75'),q('1.2'),q('1'),q('14.1'),[1200,6000,36,18,110,q('.7'),11,70,q('.5')]),
 ('V075',v75,q('2.8'),q('1.22'),q('1.1'),q('14.6'),[1200,6000,36,16,110,q('.6'),10,70,q('.4')]),
 ('V076',rows_of('V076-chi7-rank-10-replay.py'),q('2.81'),q('1.25'),q('1.1'),q('15.7'),[1400,3100,51,8,16,q('.36'),17,45,q('.84')]),
 ('S094',[r[1] for r in rows_of('S094-chi7-ranks-11-13-replay.py')],q('3'),q('1.35'),q('1.1'),q('19.1'),[3000,20000,20000,20,150,150,20,150,150])]:
 maxima=[F(0)]*9
 for row in rows:
  _,aa,cc=row;a=[F(int(x),10**12) for x in aa]
  def fld(ls,k):
   val=norm(ls,S)*E**k
   d=norm([i*x for i,x in enumerate(ls)][1:],S)*SP*E**k
   if k:d+=norm(ls,S)*k*E**(k-1)*SP/4
   return val,d
  v=[]
  for base,k,tilt,j in [([F(0)]+a[:9],0,a[23:29],3),([F(0)]+a[9:16],0,a[29:35],4),(a[16:23],5,a[35:41],6)]:
   x,dx=fld(base,k);y,dy=fld(tilt,j);v.extend([x+W*y,dx+y+W*dy,y])
  maxima=[max(x,y) for x,y in zip(maxima,v)]
 assert all(a<b for a,b in zip(maxima,limits)),(fn,maxima,limits)
 print(fn,'field, r-derivative, u-derivative majorants',*[float(x) for x in maxima])

# Broad V074 complex bounds reconstructed directly from the displayed formula.
r=u=F(16); G=F(257); H=F(17);mu=q('.7');alpha=q('.15')
phi,phir,phiu=1200,6000,36;Psi,Psir,Psiu=18,110,q('.7');psi,psir,psiu=11,70,q('.5')
f=(1+q('.411')*q('.74'))*(25+F(3,8)+16*q('.55')/8)+q('.74')*(256*3/q('1.9')+256*q('.55'))/8
D=u*(phi+alpha*f+16*Psi+r*psi*(7*u+r*r*H))+G*(2*r*psi+r*r*psir+r**3*H*psiu)
def grad(p,z):return r*r*G*((p+r*H*z)**2+u*u*H*H*z*z)
cost=(grad(phir,phiu)/40+F(6,5)*(D*D/(1-mu)+16*grad(Psir+u*psi,Psiu)/mu))/q('1.9')
assert D<10**8 and cost<10**19
# All radial fields and derivatives fit 1e6 from sums of |c_i| 2.75^i.
for row in v74:
 c=[F(x,10**17) for x in row[2]]
 for x in [c[:16],c[16:32],c[32:43],c[43:55]]:
  assert norm(x,q('2.75'))<10**6
  assert norm([i*z for i,z in enumerate(x)][1:],q('2.75'))<10**6
assert 2*F(10**25,10**-0)/q('.0001')**3*6*q('1e-52')<q('1e-9')
print('V074 divergence/complex Cauchy budgets verified with ample reserve')

# G103's untapered common fields, with no pressure-dependent choice of gauge.
S=q('3.25')
def dpnorm(a):return norm([i*x for i,x in enumerate(a)][1:],S)
for row in rows_of('G103-chi7-ranks-36-40-replay.py','ROWS'):
 an=list(map(q,row[-3]));ax,bx,*pol,c0,alpha=an
 phi=abs(ax)+q('3.56')*abs(bx)+norm(pol[:7],S)
 rphi=q('3.56')*(abs(ax)+q('41')**2*abs(bx))+F(17,8)*dpnorm(pol[:7])
 assert phi<40 and rphi<150
 assert norm([0]+pol[7:12],S)<q('.33') and dpnorm([0]+pol[7:12])<q('.40')
 assert norm(pol[12:17],S)<q('.015') and dpnorm(pol[12:17])<q('.015')

# G105 tapered fields: same exact quarter-cell enclosure independently used
# above by G106's preflight; only the nine G105 witness rows enter here.
mx=[F(0)]*12
for row in rows_of('G105-chi7-ranks-14-16-replay.py','ROWS'):
 n,*_=row;an=list(map(q,row[-3]));fields=[(an[2:9],0),([F(0)]+an[9:14],0),(an[14:19],4),(an[19:23],3),(an[23:27],4),(an[27:31],6)]
 l=q('1.95')
 while l<caps[n][1]:
  r=min(l+F(1,4),caps[n][1]);s=max(abs(4*(v-F(9,2))/(v+4)) for v in [l,r]);tau=q('8.5')/(l+4);sp=34/(l+4)**2
  vals=[];ders=[]
  for co,k in fields:
   v=norm(co,s);dv=norm([i*x for i,x in enumerate(co)][1:],s)*sp
   vals.append(v*tau**k);ders.append(dv*tau**k+(k*v*tau**(k+1)/q('8.5') if k else 0))
  mx=[max(a,b) for a,b in zip(mx,vals+ders)];l=r
assert all(x<q(y) for x,y in zip(mx,['33','.32','.05','.77','.021','.011','6','.08','.11','1.23','.037','.022']))
print('G103 and all nine G105 field/sensitivity inputs passed')

def expneg(x):
 # Even 400th partial sum is an upper bound, and subtracting the first
 # omitted term gives the lower bound (terms decrease beyond that point).
 t=F(1);z=F(1)
 for k in range(1,401):t*=(-x)/k;z+=t
 return z-x**401/factorial(401),z
root2pi=q('.79788456080286535587989211986876373695171726233')+q('1e-43')
for n in range(14,41):
 alpha=(root2pi if n%2 else F(1))/prod(range(n-2,0,-2))
 rt=F(isqrt(n*10**100)+1,10**50)
 assert alpha*rt**n*expneg(F(n,2))[1]<q('3.56')
 assert alpha*q('14.5')**n*expneg(q('14.5')**2/2)[1]<q('1e-22')
for n in [11,12,13]:
 alpha=(root2pi if n%2 else F(1))/prod(range(n-2,0,-2))
 assert alpha*q('13.5')**n*expneg(q('13.5')**2/2)[1]<q('1.1e-29')
 # Fourier absolute 43rd derivative, conservatively overbounded.
 assert alpha*q('13.5')**n*2**22*factorial(21)/(factorial(43)*2**43)<q('1e-28')
print('Exact global L maxima, long tails and S094 derivative remainder bounds passed')
assert 6<q('2.65151787898')**2<q('2.66323247469')**2<8
assert 7<q('2.8425131942320701928118988761091603157514654763730377')**2<q('2.8425131942320701928118988761091603157514654763730378')**2<9
print('Strict rank-seven/rank-eight local-stability radius windows passed')

"""Independent directed exact verification of the R146 scalar kernel table."""
from fractions import Fraction as Q
from math import isqrt, factorial, comb
class I:
 def __init__(self,a,b=None):
  if isinstance(a,I): self.l,self.u=a.l,a.u;return
  self.l=Q(a); self.u=Q(a if b is None else b); assert self.l<=self.u
 def __add__(self,b):
  b=I(b);return I(self.l+b.l,self.u+b.u)
 __radd__=__add__
 def __neg__(self):return I(-self.u,-self.l)
 def __sub__(self,b):return self+-I(b)
 def __rsub__(self,b):return I(b)+-self
 def __mul__(self,b):
  b=I(b);p=[a*c for a in [self.l,self.u] for c in [b.l,b.u]]
  return I(min(p),max(p))
 __rmul__=__mul__
 def __truediv__(self,b):
  b=I(b);assert b.l*b.u>0;return self*I(1/b.u,1/b.l)
 def __rtruediv__(self,b):return I(b)/self
 def __pow__(self,k):
  if k==0:return I(1)
  if k<0:return 1/(self**(-k))
  if k%2:return I(self.l**k,self.u**k)
  a,b=self.l**k,self.u**k
  return I(0 if self.l<=0<=self.u else min(a,b),max(a,b))
def itroot(n,k):
 if k==2:return isqrt(n)
 lo=0;hi=1<<(n.bit_length()//k+1)
 while lo+1<hi:
  m=(lo+hi)//2
  if m**k<=n:lo=m
  else:hi=m
 return lo
def root(t,k=2):
 t=I(t);assert t.l>=0;B=10**15
 lo,hi=[itroot(int(a*(B**k)),k) for a in [t.l,t.u]]
 return I(Q(lo,B),Q(hi+1,B))
def expneg(x):
 x=I(x); assert 0<=x.l<=x.u<1
 def part(a,r):return sum((-1)**j*a**j/factorial(j) for j in range(r+1))
 return I(part(x.u,11),part(x.l,12))
pi=I('3.14159265358979','3.14159265358980')
ga=1/root(2*pi)
m=[I(Q(1,2)),ga]
for j in range(33):m.append((j+1)*m[j])
def tr(k,t):
 t=I(t);assert 0<=t.l<=t.u<=4
 def poly(x,r):
  return sum((-1)**j*x**(k+1+2*j)/(2**j*factorial(j)*(k+1+2*j)) for j in range(r+1))
 return ga*I(poly(t.l,49),poly(t.u,50))
def B(n,k):return comb(n,k) if 0<=k<=n else 0
for k in range(2,9):
 v=root(3*k+1);w=m[3*k+1]/m[3*k]
 s=2*v*(v-w);t=(4*v*v+1)*w-4*v**3
 assert s.l>Q('.489') and t.u<Q('-.023')
rows=[
('0','.25','.25',[285,106,109],[1657,541,228,93,41,18,9,1,0],'.017'),
('.25','.5','.354',[277,106,109],[1309,631,324,162,83,44,24,5,3],'.026'),
('.5','.65','.404',[239,77,74],[1202,734,430,243,137,78,45,11,6],'.010'),
('.65','.75','.434',[217,64,60],[1149,795,508,310,187,113,69,18,11],'.012'),
('.75','.85','.461',[197,55,49],[1102,829,566,367,234,149,94,25,16],'.009'),
('.85','.925','.481',[183,49,43],[1079,873,633,435,293,195,130,35,23],'.021'),
('.925','1','.5',[171,43,37],[1049,907,689,496,349,243,169,46,31],'.028')]
for l,h,Z,a,c,low in rows:
 l,h,Z=map(Q,(l,h,Z));H=max(Q(1,2),h)
 assert Z**2>=h/4
 al=root(H/2)/3
 t1=1/root(al);t2=I(1/Z)
 if t1.u<=t2.l:
  v0=t1
  aI=tr(6,t1)/18+(tr(2,t2)-tr(2,t1))/H+(m[0]-tr(0,t2))/(H*Z**2)
 elif t2.u<=t1.l:
  v0=t2
  t=root(Q(18)/(H*Z**2),6)
  aI=tr(6,t)/18+(m[0]-tr(0,t))/(H*Z**2)
 else: raise AssertionError('indeterminate endpoint order')
 bI=(tr(7,v0)-al*tr(9,v0))/18
 cI=(11*tr(8,v0)-18*al*tr(10,v0)+7*al**2*tr(12,v0))/216
 assert all((t*Q('.942')).l>Q(v,1000) for t,v in zip([aI,bI,cI],a))
 cs=[I(0) for _ in range(9)]
 for k in range(2,9):
  v=root(3*k+1);d=3*v/4;f=1+d*Z
  e=(1+Q('.065')*root(pi)/2)*expneg(Q('.065')*v*root(1-l))
  U=I(min(Q(1),e.l),min(Q(1),e.u))
  p=Q(3,4)*Z/f
  u=m[3*k]*U*sum(l**j for j in range(k-1))*Z**(k-2)/(3**k*factorial(k)*f**k)
  cs[k-2]+=u
  cs[k-1]+=u*Q('.24')*k*p/v
  cs[k]+=u*Q('.24')*k*(k+1)*p*p
 assert all(t.l>=Q(v,10000) for t,v in zip(cs,c))
 D=1+Q('1.98')*Z
 P=[(4,j,Q(cj,10000)) for j,cj in enumerate(c)]
 P+=[(2,0,Q(a[0],1000)-Q('.56')),(1,1,Q(a[1],1000)*Z),(0,2,Q(a[2],1000)*Z**2)]
 vals=[]
 for i in range(13):
  v=sum(z*sum(Q(B(p,j)*B(12-p-q,i-q-j),B(12,i))*D**(p-j) for j in range(p+1)) for p,q,z in P)
  vals.append(v)
 assert min(vals)>Q(low)
 print('h interval',float(l),float(h),'minimum sign',float(min(vals)))
print('All 7 directed R146 moment and Bernstein checks passed')

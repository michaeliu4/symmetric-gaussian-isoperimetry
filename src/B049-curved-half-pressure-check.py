"""Exact one-variable checks for a curved support-pressure comparison (B049)."""
from fractions import Fraction as F
from math import factorial, comb, prod
def q(v):return F(str(v))
def add(a,b):
 c=[F(0)]*max(len(a),len(b))
 for i,w in enumerate(a):c[i]+=w
 for i,w in enumerate(b):c[i]+=w
 return c
def sc(a,k):return [x*k for x in a]
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
def pt(a,k):
 r=[F(1)]
 for _ in range(k):r=mul(a,r)
 return r
def ev(a,x):return sum(t*x**i for i,t in enumerate(a))
def bern(a,l,r):
 n=len(a)-1
 c=[(r-l)**k*sum(a[i]*comb(i,k)*l**(i-k) for i in range(k,n+1)) for k in range(n+1)]
 return [sum(c[k]*F(comb(j,k),comb(n,k)) for k in range(j+1)) for j in range(n+1)]
def pos(a,D):
 b=bern(a,F(0),D)
 assert min(b)>0
 return min(b)
c0,c1=map(q,['.56418958354775','.56418958354777'])
D0,D1=map(q,['.0742937409585','.0742937409586'])
p0=q('.5497335779825')
B=q('.06454')
g=[B,q('3.5165'),q('-.4875'),q('3.5')]
gp=[i*x for i,x in enumerate(g) if i]
M=[c1,-B,q('-1.5')]
L=[p0+B*D0+q('1.5')*D0**2,-B,q('-1.5')]
y=add([q('1.9999')],sc(mul(gp,M),-1))
gy=add(y,g)
n=add([c1],sc(L,-1))
l3=pt(L,3)
log_pos=add(add(mul(n,pt(L,2)),sc(mul(pt(n,2),L),F(-1,2))),sc(pt(n,3),F(1,3)))
log_neg=[F(0)]+[F(-2**i,i) for i in range(1,7)]
W=add(mul(l3,add(mul(gy,add(sc(y,q('.329')),sc(g,-3))),mul(add([F(1)],g),y))),sc(mul(gy,add(mul(sc(log_neg,3/c1),l3),sc(log_pos,3/c0))),-1))
for name,f in [('L',L),('c1-L',n),('g',g),('y',y),('g-y',add(g,sc(y,-1))),('W',W)]:
 print(name,'degree',len(f)-1,'global Bernstein minimum',float(pos(f,D1)))
assert pos(gp,D1)>0
G=[F(0)]+[p/F(i) for i,p in enumerate(g,1)]
assert p0+ev(G,D0)>c1
# Refined inwards sweep of T121 compares p_75 with c exp(b^2/(2*1.854)).
x=(74+B**2/q('1.854'))/128
e=sum(x**k/factorial(k) for k in range(25))+x**25/factorial(25)/(1-x/26)
d=prod(range(1,74,2))
a=F(2*74**74,d*d)
assert a>e**128
print('anchor-perimeter contradiction margin >',float(p0+ev(G,D0)-c1))
print('rank-75 squared modal-width comparison factor >',float(a/e**128))

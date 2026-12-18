"""Independent exact scalar checks for T120, excluding all half-core ranks <= 40."""
from fractions import Fraction as Q
from math import factorial
def q(s): return Q(str(s))
def add(p,r):
 a=[Q(0)]*max(len(p),len(r))
 for k,v in enumerate(p): a[k]+=v
 for k,v in enumerate(r): a[k]+=v
 return a
def sc(p,v):return [v*t for t in p]
def mul(p,r):
 a=[Q(0)]*(len(p)+len(r)-1)
 for i,v in enumerate(p):
  for j,w in enumerate(r):a[i+j]+=v*w
 return a
def val(p,x):return sum(t*x**i for i,t in enumerate(p))
A=[q('.24'),q('-.3')];g=[q('.065'),q('3.49')];o=add([Q(1)],A)
m=[q('.56283'),q('-.065'),q('-1.5')];M=[q('.56419'),q('-.065'),q('-1.5')]
D0=q('.0742937');D1=q('.0743');p0=q('.5497335')
assert p0+q('.065')*D0+q('1.5')*D0**2>q('.56284')
assert p0+q('.065')*D0+q('3.49')*D0**2/2>q('.564194')
assert Q(1)/q('.56419')**2<q('3.14159265358')
assert q('5.317')**2<9*q('3.14159265358')<9*q('3.14159265360')<q('5.318')**2
assert q('9.0')**2*q('3.14159265360')<16**2
assert (3*3*q('3.14159265358'))/16>q('1.329')**2
L=add(add(sc(mul(g,o),q('1.329')), [Q(1)]),sc(mul(A,g),-1))
H=add(add(mul(A,L),sc(mul(g,o),-3)),sc(mul(o,[Q(0),Q(2),Q(2),Q(8,3)]),q('5.317')))
W=add(mul(m,H),sc(mul(o,add([q('.56419')],sc(m,-1))),-q('5.318')))
d2=[i*(i-1)*e for i,e in enumerate(W) if i>=2]
assert d2[0]+sum(max(Q(0),p)*D1**i for i,p in enumerate(d2) if i)<0
assert val(W,0)>q('.00238') and val(W,D1)>q('.00114')
V=add(add([Q(2)],sc(mul(A,g),-1)),sc(M,-q('3.49')))
assert V == [q('.0153769'),q('-.59125'),q('6.282')]
assert V[2]>0 and V[1]**2<4*V[0]*V[2]
# \rho_40^2(\sqrt{39}) / c^2.
y=(39+q('.065')**2)/64
E=sum(y**j/factorial(j) for j in range(15))+y**15/factorial(15)/(1-y/16)
a= q('3.14159')*Q(39**39,(2**19*factorial(19))**2)
assert a > E**64*q('1.000046')
print('W =',*[float(w) for w in W])
print('W endpoints:',float(val(W,0)),float(val(W,D1)),'and W strictly concave')
print('strict quadratic barrier discriminant:',float(V[1]**2-4*V[0]*V[2]))
print('final perimeter lower:',float(p0+q('.065')*D0+q('3.49')*D0**2/2))
print('rank-40 squared modal-width comparison factor >',float(a/E**64))

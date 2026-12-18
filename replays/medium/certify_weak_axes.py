"""Exact tensor Bernstein checks of weak-axis scalar inequalities.
Reconstruct f and q from S21, V274 and V275. Include both support-join pieces.
"""
import sympy as s
from math import comb
from collections import deque
q=s.Rational
x,D,y,u,v=s.symbols('x D y u v')
def tensor(expr):
 p=s.Poly(s.expand(expr),u,v,domain=s.QQ);nx,ny=p.degree(u),p.degree(v)
 return [[sum(p.coeff_monomial(u**i*v**j)*q(comb(a,i),comb(nx,i))*q(comb(b,j),comb(ny,j)) for i in range(a+1) for j in range(b+1)) for b in range(ny+1)] for a in range(nx+1)]
def split1(a):
 l=[a[0]];r=[a[-1]]
 while len(a)>1:
  a=[(b+c)/2 for b,c in zip(a,a[1:])];l.append(a[0]);r.append(a[-1])
 return l,r[::-1]
def split2(a,axis):
 if axis==0:
  trans=list(map(list,zip(*a)));parts=[split1(row) for row in trans]
  return [list(map(list,zip(*(p[k] for p in parts)))) for k in range(2)]
 parts=[split1(row) for row in a];return [[p[k] for p in parts] for k in range(2)]
def cert(a):
 queue=deque([(a,0)]);margin=None;leaves=0;dep=0
 while queue:
  aa,d=queue.popleft();m=min(min(row) for row in aa)
  if m>0:margin=m if margin is None else min(m,margin);leaves+=1;dep=max(dep,d);continue
  assert d<20,('not certified',d,float(m))
  queue.extend((p,d+1) for p in split2(aa,d%2))
 return float(margin),dep,leaves
cases=[
 ('S21',q('.495'),q('.65'),q('.971'),q('.80'),q('.20'),q('6.66')-8*D-27*D**2,q(43), (1+q('.70')*q('.0324'))*(q('2.62')*y-q('.58')*D-4*x*x-q('.62')*x-q('.0324')*((q('2.116')+q('7.86')*y)*x*x-6*x**3))),
 ('V274',q('.494'),q('.655'),q('.966'),q('.78'),q('.24'),q('6.744')-q('8.27')*D-q('27.04')*D**2,q(43), q('1.027')*(q('2.62')*y-q('.62')*D-4*x*x-q('.62')*x-q('.04')*((q('7.86')*y+q('2.15'))*x*x-q('7.15')*x**3-q('3.7')*x**4))),
 ('V275-fixed',q('.492'),q('.675'),q('.959'),q('.78'),q('.25'),q('6.73')-q('8.53')*D-q('27.04')*D**2,q(43), q('1.0319')*(q('2.62')*y-q('.62')*D-4*x*x-q('.62')*x-q('.0484')*((q('7.86')*y+q('2.16'))*x*x-q('7.10')*x**3-q('3.6')*x**4)))]
for name,g,end,inter,low,cap,Q,m,f in cases:
 join=inter-low
 # Ratio f/(y-x) is increasing in y; its derivative numerator does not contain y.
 deriv=s.expand(s.diff(f,y)*(y-x)-f)
 print(name,'ratio-derivative',cert(tensor(deriv.subs({x:g+(end-g)*u,D:cap*v}))))
 for i,(a,b,yy) in enumerate([(0,join,inter-D),(join,cap,low)]):
  ff=f.subs(y,yy);p=ff**2-(Q-m*(x-g))*(yy-x)**2
  print(name,'piece',i,'D',a,b,'square',cert(tensor(p.subs({x:g+(end-g)*u,D:a+(b-a)*v}))))
  print(name,'weak endpoint positivity',cert(tensor(ff.subs({x:g,D:a+(b-a)*v}))))
print('All active weak-axis scalar signs verified, including support joins.')

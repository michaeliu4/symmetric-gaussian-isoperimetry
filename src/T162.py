import sympy as S
from math import comb
s=S.symbols('s')
q=s*s;H=(s-1)**2*(1+s)
r=lambda x:S.Rational(str(x))
D=r(1.7)+r(2.6)*(q-1)+r(5.75)*H
def check(xx,a,b,k=0):
 out=[]
 for c in xx:
  pol=S.Poly(c,s)
  n=pol.degree()
  y=S.Poly(c.subs(s, a+s if b is None else a+(b-a)*s).expand(),s)
  if b is None:
   if min(y.all_coeffs())>=0:return k
   continue
  cc=[y.nth(i)/comb(n,i) for i in range(n+1)]
  if all(sum(comb(j,i)*cc[i] for i in range(j+1))>=0 for j in range(n+1)):return k
 assert b!=None and k<12,(a,b,k)
 t=(a+b)/2
 return max(check(xx,a,t,k+1),check(xx,t,b,k+1))
def test(xx,v):
 return max([check(xx,r(a),r(b) if b!=None else None) for a,b in v])
A=S.cancel((D*(1/r(1.7)+(1/r(1.7)-r(2.6)/r(1.7)**2)*(q-1)+r(.166)*H)-q)/(s-1)**2)
print('D, q/D',test([D],[(0,1),(1,None)]),test([A],[(0,1),(1,2),(2,None)]))
for a,w,t,c in [(0,.60,.65,.135),(.24,.50,.65,.135),(.30,.40,.65,.135),(.35,.30,.7,.135),(.38,.36,.7,.135),(.4,.33,.7,.135),(.45,.31,.65,.135),(.5,.10,.30,.19),(.707,0,0,.19)]:
 a,w,t,c=map(r,[a,w,t,c]);res=[]
 for i,tail in enumerate([0,r(.02)*(s-1)**4,r(.11)*s]):
  u,v=(16*w,(1+q)**2*(3+q)) if not i else (w*(q*q+t*q*(q-1)+t*t*(q-1)**2/2),s**9)
  A=(u+r(.012)*v)*D;B=29*(tail+c*max(0,a-r(.20))**2);P=A+(B-1)*v
  res.append(test([P,4*A*B*v-P*P],[(0,1)] if not i else [(1,2),(2,4),(4,6),(6,None)]))
 print(a,res)

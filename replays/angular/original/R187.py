import sympy as S
from math import comb
r,w,t=S.symbols('r w t')
def Q(v):return S.Rational(str(v))
def bb(f,a,b,n):
 t=a+(b-a)*S.Symbol('z')
 p=S.Poly(f(t),S.Symbol("z"))
 assert p.degree()<=n,p.degree()
 return [sum(p.nth(i)*comb(j,i)/comb(n,i) for i in range(j+1)) for j in range(n+1)]
def bb2(f,a,b,c,d,N,M):
 z,h=S.symbols('z h')
 p=S.Poly(f(a+(b-a)*z,c+(d-c)*h),z,h)
 assert p.degree(z)<=N and p.degree(h)<=M,p.degree_list()
 print('wb',float(min(sum(p.nth(i,j)*comb(s,i)*comb(t,j)/(comb(N,i)*comb(M,j)) for i in range(s+1) for j in range(t+1)) for s in range(N+1)for t in range(M+1))))
def f(r):
 t=1+r/3+r**2/(36+6*r)
 p=S.cancel(((1-Q(.07)*r**2)*t**3-1-r*t)*(36+6*r)**3/r**2)
 return p
print('Y',min(bb(f,0,Q(.41),6)))
def z(w,r):
 U=w*(Q(.22)+w)/3
 X=U*r
 return (1+Q(.016)*w)*(1+X+X**2/2+X**3/6)-1+Q(.07)*r*r-(1+Q(1.009)*r)*X
for a,b in [(1.75,2.5)]:bb2(lambda w,u:z(w,u*w),Q(a),Q(b),0,Q(.164),10,3)
def scalar(c0,goal):
 c=Q(c0);R=Q('1.4142')
 def Js(j):
  w=S.Symbol("v")
  return S.div(j*w**(j+2)-(j+2)*w**j+2,(w-1)**2)[0]
 def p(t):
  A=1+t*t;B=1-t*t;C=A+R*B;E=B+2*t
  def J(j):
   # R^j A^j B²C²
   return sum(S.Poly(Js(j)).nth(i)*A**(5-j+i)*(R*B)**(j-i)for i in range(j+1))/(2*R**(2+j))
  pp=Q('1.253315')*(J(1)+c*c*J(3)/2+c**4*J(5)/8)-c*A**3*C**2/4-c**3*(A*A+B*B)*A*C**2/12
  return Q(goal)*A**5*C**2-E*B*pp
 vals=[float(min(bb(p,Q(a),Q(b),14))) for a,b in [(0,.25),(.25,.5),(.5,1)]]
 print('scalar',c0,goal,vals)
for goal in [.1325]:scalar(.204,goal)


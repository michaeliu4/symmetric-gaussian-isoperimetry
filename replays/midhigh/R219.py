
from math import comb
import sympy as S
from sympy import Rational as Q
def f(x):return Q(str(x))
def clock():
 u=S.Symbol('u')
 R=1-u
 ptab=[[209113,856603,4220162,7322442139,-12927077213,15713925728,-17567663807,13663277581,-6827669870],[566157,2244406,11150990,-7743626743,9634645079,-13034085839,15138611751,-11209025590,6177209760],[914604,3625745,18013960,86205422,-21333942154,4221288522,-35421907064,33900266357,-51941398246],[224115,918054,4522908,21399748,14121158427,-20358191808,18205760556,-12559297803,563485872]]
 for j,v in enumerate(ptab):
  a,x,b=map(f,[.27717,.25785,.28194] if j in (0,3) else [.16,.27717,.26824])
  h=R+4*x*u; ha=R+4*a*u; hc=R+4*f(.27717)*u
  p=sum(Q(c,10**9)*u**k for k,c in enumerate(v))
  H=(4*u*h+(4*u+b*R)*R-x*R**2)*p-R**3*h*p.diff(u)/4
  G=[16*R*u*(4*u-f(.685)*R),16*R*u*(f(.730)*R-4*u),64*u**2*(f(1)*R-4*u),64*R*u**2*(f(.26824)*R+4*u-f(.93)*hc)][j]
  pol=S.Poly(G-(R*H.diff(u)+2*H)*ha**2*(hc if j==3 else 1),u)
  c=min([p.subs(u,0),-H.subs(u,0)]+[sum(pol.nth(k)*Q(comb(i,k),comb(32,k)) for k in range(i+1)) for i in range(33)])
  print('weight',j,float(c))
  assert c>f(.00020)
clock()

def p(v):
 return Q(str(v))
def check1(expr,y,l,r,N=None):
 z=S.Poly(expr,y);n=(N or z.degree())
 h=z.compose(S.Poly(p(l)+(p(r)-p(l))*y,y)); c=[sum(h.nth(k)*Q(comb(i,k),comb(n,k)) for k in range(i+1)) for i in range(n+1)]
 print(z.degree(),n,float(min(c)))
 assert min(c)>0
def checks():
 y=S.Symbol('y')
 z=p(.12)*(y*y+p(.26824)*y+1)*(y+p(.54))**2-y*(y-p(.76))**2
 check1(z,y,.12,2.61,80)
 for b,l,X in [(.27140,.26824,.98422),(.28194,.27842,.98308)]:
  for K,t in [(3.45,.753),(2.65,.627),(2.5,.603),(2.44,.594)]:
   U=p(K)*(p(X)-y)
   T=p(.604)*(2*y-p(l)**2*y*(2*y-U)-1+p(b)**2*y)+p(.49)*U
   check1(p(t)-T,y,.68,X)
checks()
def cmp(m,o,b,l,Ymax,jj,ss,lo,hi):
 y,v=S.symbols('y v')
 if m==2:m=2*y
 else:m=p(m)
 b=p(b);l=p(l);Y=p(Ymax)-y; B=b*b*y; L=p(2.5)*Y*v
 g=p(.507)-b*b*(y+L)/4
 T=p(.545)*(m-1+B)+p(jj)*L
 C=1-b*(b*y+p(.35)+p(1.588)*T)
 s=p(ss)
 W=(1+b/p(o))*Y-l/p(o)*L-p(.93)*l*Y**2
 u0=(1-B)**2*(1+p(.11)*l)**2*C*s
 u1=(s+1)*b*b*(T-L*C)
 w=p(.52)-p(1.9)*(y-p(.8))
 eps=(1+b*y)*(y-g)*w*w
 e=(1+b*g)*(1-w)**2
 V=g+2*w*(y-g)+w*w*(g-(2+l*y)*y)
 h=1+l*g
 j=V*h*h+e*(y-g)*(2*h+b*(y-g))
 d=(((m*g-(g+eps)*(1-l*l*y)-V*b*b*L-e*W)*h*h)*u0-j*u1)
 Z=S.Poly(d,y,v)
 print(float(o),m,Z.degree_list(),end=" ")
 lo=p(lo);hi=p(hi)
 m1,m2=Z.degree_list()
 W0=S.Poly(Z.as_expr().subs(y,lo+(hi-lo)*y).expand(),y,v)
 for N in (100,):
  P0=[[sum(W0.nth(k,j)*Q(comb(i,k),comb(N,k)) for k in range(min(m1,i)+1)) for j in range(m2+1)] for i in range(N+1)]
  lower=min(sum(P0[i][j]*Q(comb(h,j),comb(m2,j)) for j in range(h+1)) for i in range(N+1) for h in range(m2+1))
  print(N,float(lower),end=' ')
  if lower>0:break
 print()
 assert lower>0
for data in [
 (.2714,.26824,.98422,.60,.5,.68,.98422),
 (.2805,.27842,.9742,.653,.5,.68,.717),
 (.28194,.2805,.98308,.653,.5,.68,.717),
 (.2805,.27842,.9742,.653,.565,.68,.9742),
 (.28194,.2805,.98308,.653,.565,.68,.98308)]:
 print(data)
 for o in [.685,.730]:
  for m in [1.36,2]:cmp(m,o,*data)
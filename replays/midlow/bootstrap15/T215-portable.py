
from math import comb
import sympy as S
from sympy import Rational as Q
def f(x):return Q(str(x))
def clock():
 u=S.Symbol('u')
 R=1-u
 ptab=[[247231,1001284,4976826,7378523993,-12195504855,14635794227,-16361333536,12433294891,-6268155284],
 [582828,2333643,11624588,-7720800599,9160294366,-12275090678,13849538930,-9938154354,5651656521],
 [637967,2554421,12724349,70847084,-21285829411,3312332996,-36500065547,36311288805,-57597867933],
 [761493,3084045,15329075,62056823,14462676641,-18249283898,15391590194,-9781894207,-1904406842]]
 for j,v in enumerate(ptab):
  a,x,b=map(f,[.2581,.2495,.262] if j in (0,3) else [.16,.2581,.2591])
  h=R+4*x*u; ha=R+4*a*u; hc=R+4*f(.2581)*u
  p=sum(Q(c,10**9)*u**k for k,c in enumerate(v))
  H=(4*u*h+(4*u+b*R)*R-x*R**2)*p-R**3*h*p.diff(u)/4
  G=[16*R*u*(4*u-f(.690)*R),16*R*u*(f(.728)*R-4*u),64*u**2*(f(.992)*R-4*u),64*R*u**2*(f(.2591)*R+4*u-f(.93)*hc)][j]
  pol=S.Poly(G-(R*H.diff(u)+2*H)*ha**2*(hc if j==3 else 1),u)
  c=min([p.subs(u,0),-H.subs(u,0)]+[sum(pol.nth(k)*Q(comb(i,k),comb(32,k)) for k in range(i+1)) for i in range(33)])
  print('weight',j,float(c))
  assert c>f(.000178)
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
 X=p(.9854); b=p(.262); l=p(.2591)
 z=p(.116)*(y*y+p(.2591)*y+1)*(y+p(.54))**2-y*(y-p(.74))**2
 check1(z,y,.116,2.5,60)
 for K in (p(3.16),p(2.5)):
  U=K*(X-y)
  T=p(.604)*(2*y-l*l*y*(2*y-U)-1+b*b*y)+p(.429)*U
  check1((p(.653) if K>3 else p(.59))-T,y,.672,.9854)
checks()
def cmp(m,o):
 y,v=S.symbols('y v')
 if m==2:m=2*y
 else:m=p(m)
 b=p(.262); l=p(.2591); Y=p(.9854)-y; B=b*b*y; L=p(2.5)*Y*v
 g=p(.50565)-p(.0172)*(y+L)
 T=p(.545)*(m-1+B)+p(.617)*L
 C=1-b*(b*y+p(.355)+p(1.572)*T)
 # s=.772-.1714/y
 s=p(.772)*y-p(.1714)
 W=(1+b/p(o))*Y-l/p(o)*L-p(.93)*l*Y**2
 u0=(1-B)**2*(1+l/10)**2*C*s
 u1=(s+y)*b*b*(T-L*C)
 w=Q(1,2)-p(2.1)*(y-p(.8))
 eps=(1+b*y)*(y-g)*w*w
 e=(1+b*g)*(1-w)**2
 V=g+2*w*(y-g)+w*w*(g-(2+l*y)*y)
 h=1+l*g
 j=V*h*h+e*(y-g)*(2*h+b*(y-g))
 d=(((m*g-(g+eps)*(1-l*l*y)-V*b*b*L-e*W)*h*h)*u0-j*u1)
 Z=S.Poly(d,y,v)
 print(float(o),m,Z.degree_list(),end=" ")
 lo=p(.672);hi=p(.9854)
 m1,m2=Z.degree_list()
 W0=S.Poly(Z.as_expr().subs(y,lo+(hi-lo)*y).expand(),y,v)
 for N in (100,):
  P0=[[sum(W0.nth(k,j)*Q(comb(i,k),comb(N,k)) for k in range(min(m1,i)+1)) for j in range(m2+1)] for i in range(N+1)]
  lower=min(sum(P0[i][j]*Q(comb(h,j),comb(m2,j)) for j in range(h+1)) for i in range(N+1) for h in range(m2+1))
  print(N,float(lower),end=' ')
  if lower>0:break
 print()
 assert lower>0
for o in [.690,.728]:
 for m in [1.345,2]:cmp(m,o)

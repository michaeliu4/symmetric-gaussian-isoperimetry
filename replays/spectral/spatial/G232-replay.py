# G166 angular interpolation audit. Integer gates and openly given reproducing estimates.
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import factorial,isqrt
Z=10**10
def rd(x):
 return -(-Z*x.numerator//x.denominator)
def dn(x):
 return x.numerator*Z//x.denominator
@cache
def loglo(x):
 assert F(4,100)<=x<=4
 t=(x-1)/(x+1)
 # repeated halving by 2, then series
 if x<F(1,2):return loglo(2*x)-F(693147180560,10**12)
 if x>2:return loglo(x/2)+F(693147180559,10**12)
 return F(dn(2*sum(t**(2*i+1)/(2*i+1) for i in range(14))),Z)-F(1,10**12)
def explow(t):
 # 1/2^j reduction, Taylor through 8 at t/256, rounding upward
 if t>22*Z:return 0
 if t<0:return Z-t
 h=Z
 for j in range(8,0,-1): h=Z-(-t*h//(256*j*Z))
 h+=1
 for j in range(8):h=-(-h*h//Z)
 return Z**2//h
@cache
def A(x,y):
 if not y:return 0
 return rd((x*y-loglo(1+x*y))/x**2)
@cache
def weights(y,x,r,v):
 w=F(267622 if y<0 else 267620,10**6)
 c=F(529857 if y<0 else 529859,10**6)*y;d=F(898713 if y<0 else 898715,10**6)*y
 h=lambda t:(1+t*x)*max(0,(1+t*x)*(1+t*r)-v*t*t)
 B=w*h(d)/(w*h(d)+(1-w)*h(c)) if h(c) else 0
 return B*B/w,(1-B)**2/(1-w)
@cache

def Q(x,r,V,v,y):
 # G166 one-node upper: Q(E,D)=E+D t/(exp t-1)
 D=(1+F(4,5)*x*v*y)**2*max(0,1+F(4,5)*r*v*y)
 E=V*y**4*v**4/4
 if not E:return rd(D)
 if not D:return rd(E)
 if E>=40*D:return rd(E)+1
 z=dn(E/D)
 if z==0:return rd(D+E)
 h=Z
 for j in range(13,1,-1):h=Z+z*h//(Z*j)
 return rd(E+D*Z/h)
@cache
def J(x,p):
 def g(y):return F('.33')*F('.73')**2*(max(0,y-F('.18'))/F('.55'))**3
 return g(x)/x**2,((g(p)/p-g(x)/x)/(p-x)-g(x)/x**2)/p
@cache
def packets(X):
 h=F(1,10);out=[]
 for sg in (1,-1):
  for j in range(50):
   l=j*h;u=(j+1)*h
   if sg<0 and X*F('.686')*u>F(96,100):break
   mass=(u**5-l**5)/5
   y=(u**6-l**6)/(6*mass); y2=(u**7-l**7)/(7*mass)
   a=(y-l)/h
   out.append((sg,sg*l,sg*u,y,y2,a.numerator,a.denominator,dn(mass*(F('.69626') if sg==1 else F('.44414')))))
 return out
def gamma(v):
 H=1-v*v
 lo=F(isqrt(dn(Z*H)),Z)
 return lo
@cache
def A0(x,c,v,y):
 val=A(x,v*y)
 if y>0:
  val=rd(F(A(x,c*y),Z)+c*y*y*(v-c)/(1+c*y*x)+y*y*(v-c)**2/2)
 return val
@cache
def AL(X,x,c,v,b):
 out=[]
 for sg,l,u,y,y2,t,d,mm in packets(X):
  g=gamma(v) if sg<0 else (1-c*v)/gamma(c)
  price=rd((1-v*v)*(l*l*(d-t)+u*u*t)/(2*d)+sg*b*y*g)
  out.append(-(-A0(x,c,v,l)*(d-t)-A0(x,c,v,u)*t)//d+price)
 return out
@cache
def QL(X,x,r,V,v):
 return [-(-Q(x,r,V,v,l)*(d-t)-Q(x,r,V,v,u)*t)//d for sg,l,u,y,y2,t,d,mm in packets(X)]
@cache
def loss(X,p,w,r,v,b):
 j,k=J(X,p)
 g=gamma(v);s=v/g
 return rd(w*F('5.656855')+(b*(j+k*r)+b*b*k0**2/((1-b*s*X)**2*(1-b*s*p)))/g**5)
def test(row,V0,V1,n):
 x,X,p,w,k=(F(i,1000) for i in row)
 vals=[]

 rs=[F(j,10) for j in range(8) if F(j,10)<p]+[p];rs.append(p-x);rs.sort()
 for i in range(n):
  v0=V0+(V1-V0)*i/n;v1=V0+(V1-V0)*(i+1)/n;c=(v0+v1)/2
  for r,R in zip(rs,rs[1:]):
   def U(a,u):return a*u if R<=p-x else (p-a)*(p-u)
   xm=(x+X)/2;rm=(r+R)/2
   A1=AL(X,xm,c,c,F('.252'))
   Q1=[max(q,Z//10) for q in QL(X,xm,rm,U(xm,rm),c)]
   aa=packets(X)
   W=[(mm*explow(a)//q,2*Z+a,q) for (sg,l,u,y,y2,t,d,mm),a,q in zip(aa,A1,Q1)]
   for a,u,v in product([x,X],[r,R],[v0,v1]):
    q1=QL(X,a,u,U(a,u),v)
    H=sum(D*(c0-(-(-q*Z//d))) for q,(D,c0,d) in zip(q1,W))
    for b in [F('.25083'),F('.25342')]:
     val=H-sum(D*z for z,(D,_,_) in zip(AL(X,a,c,v,b),W))-Z*loss(X,p,w,u,v,b)
     vals.append((val,a,u,v,b))
 return min(vals)

for ll,rr,n,k0 in [(0,F('.58'),3,F('1.28')),(F('.57'),F('.686'),2,F('1.08'))]:
 loss.cache_clear()
 for l,r,p in [(140,250,569),(250,300,623),(300,340,666),(340,380,698)]:
  w=test([l,r,p,510,0],ll,rr,n)
  print(r,float(w[0]/Z**2),float(w[0]/Z**2)/5.656,flush=True)

# direct rational sign for native and secondary fees
import sympy as S
from math import comb
t=S.Symbol('t');R=S.Rational
for w,fee in [(2*t*t+7*(1+t)*(1-t)**2,R('.04675')),(R('1.61')+R('2.38')*(t*t-1)+R('3.8')*(1+t)*(1-t)**2,R('.16675'))]:
 P=32*w*w*R('.510')**2-(1+t*t)**5*(1-fee*w)**2
 for i in range(8):
  def bern(p):
   h=S.Poly(p.subs(t,(t+i)*R('.1175')),t);m=h.degree()
   return min(sum(h.nth(k)*R(comb(j,k),comb(m,k)) for k in range(j+1)) for j in range(m+1))
  W=bern(w);Y=bern(P);print('price',i,float(W),float(Y));assert W>0 and Y>0

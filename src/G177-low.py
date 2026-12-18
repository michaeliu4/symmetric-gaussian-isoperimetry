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
 def g(y):return F('.33')*F('.73')**2*(max(0,y-F('.24'))/F('.49'))**3
 return g(x)/x**2,((g(p)/p-g(x)/x)/(p-x)-g(x)/x**2)/p
@cache
def packets(X):
 h=F(1,10);out=[]
 for sg in (1,-1):
  for j in range(50):
   l=j*h;u=(j+1)*h
   if sg<0 and X*F('.645')*u>F(96,100):break
   mass=(u**5-l**5)/5
   y=(u**6-l**6)/(6*mass); y2=(u**7-l**7)/(7*mass)
   a=(y-l)/h
   out.append((sg,sg*l,sg*u,y,y2,a.numerator,a.denominator,dn(mass*F(56418958,10**8))))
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
  price=rd((1-v*v)*(l*l*(d-t)+u*u*t)/(2*d)+sg*b*y*g-loglo(1+b*(F('.883') if sg==1 else F('-.890'))))
  out.append(-(-A0(x,c,v,l)*(d-t)-A0(x,c,v,u)*t)//d+price)
 return out
@cache
def QL(X,x,r,V,v):
 return [-(-Q(x,r,V,v,l)*(d-t)-Q(x,r,V,v,u)*t)//d for sg,l,u,y,y2,t,d,mm in packets(X)]
@cache
def loss(X,p,w,r,v,b):
 j,k=J(X,p)
 g=gamma(v);s=v/g
 return rd(w*F('5.656855')+(b*(j+k*r)+b*b*F('1.28')**2/((1-b*s*X)**2*(1-b*s*p)))/g**5)
def test(row):
 x,X,p,w,k=(F(i,1000) for i in row)
 vals=[]
 n=3
 rs=[F(j,10) for j in range(8) if F(j,10)<p]+[p];rs.append(p-x);rs.sort()
 for i in range(n):
  v0=F('.645')*i/n;v1=F('.645')*(i+1)/n;c=(v0+v1)/2
  for r,R in zip(rs,rs[1:]):
   def U(a,u):return a*u if R<=p-x else (p-a)*(p-u)
   xm=(x+X)/2;rm=(r+R)/2
   A1=AL(X,xm,c,c,F('.175'))
   Q1=[max(q,Z//10) for q in QL(X,xm,rm,U(xm,rm),c)]
   aa=packets(X)
   W=[(mm*explow(a)//q,2*Z+a,q) for (sg,l,u,y,y2,t,d,mm),a,q in zip(aa,A1,Q1)]
   for a,u,v in product([x,X],[r,R],[v0,v1]):
    q1=QL(X,a,u,U(a,u),v)
    H=sum(D*(c0-(-(-q*Z//d))) for q,(D,c0,d) in zip(q1,W))
    for b in [F('.15'),F('.20')]:
     val=H-sum(D*z for z,(D,_,_) in zip(AL(X,a,c,v,b),W))-Z*loss(X,p,w,u,v,b)
     vals.append((val,a,u,v,b))
 return min(vals)
rows=[(220,240,585,600,650),(240,300,644,500,650),(300,350,685,400,650),(350,380,708,360,700)]
for row in rows:
 w=test(row);print(row[1],float(w[0]/Z**2),w[1:],flush=True)

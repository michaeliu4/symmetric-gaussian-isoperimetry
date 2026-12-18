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
def Q(x,r,v,y):
 D=(1+F(4,5)*x*y)**2*max(0,1+F(4,5)*r*y)
 E=v*y**4/4
 if not E:return rd(D)
 if not D:return rd(E)
 n=E.numerator*D.denominator;m=E.denominator*D.numerator
 # denominator exp(E/D)-1, 13 terms
 if n>=40*m:return rd(E)+1
 p=dn(E/D)
 if not p:return rd(D+E)
 h=Z
 for j in range(13,1,-1):h=Z+p*h//(Z*j)
 return rd(E+D*Z/h)
@cache
def J(x,p):
 def g(y):return F(12,5)*max(0,y-F(32,100))**3+10*max(0,y-F(6,10))**3
 return g(x)/x**2,((g(p)/p-g(x)/x)/(p-x)-g(x)/x**2)/p
@cache
def weight(w,k,s):
 if s>=1:
  t=k*(1-1/s**2)
  return w*(sum(t**j/factorial(j) for j in range(11))+2*t**11/factorial(11))
 t=2*s**2/(1+s**2)
 return w*t**2*F(isqrt(dn(t*Z))+1,Z)
@cache
def tilt(y,y2,sg,s,b):return rd(y2/(2*s*s)+sg*b*y/s-loglo(1+b*(F(883,1000) if sg==1 else -F(888,1000))))
@cache
def packets(X):
 h=F(1,15);out=[]
 for sg in (1,-1):
  for j in range(60):
   l=j*h;u=(j+1)*h
   if sg<0 and X*u>F(96,100):break
   mass=(u**5-l**5)/5
   y=(u**6-l**6)/(6*mass); y2=(u**7-l**7)/(7*mass)
   a=(y-l)/h
   out.append((sg,sg*l,sg*u,y,y2,a.numerator,a.denominator,dn(mass*F(56418958,10**8))))
 return out
@cache
def M1(X,x,r,v):
 out=[]
 for sg,l,u,y,y2,t,d,mm in packets(X):
  out.append((-(-A(x,l)*(d-t)-A(x,u)*t)//d,-(-Q(x,r,v,l)*(d-t)-Q(x,r,v,u)*t)//d))
 return out
@cache
def M2(X,s,b):
 return [tilt(y,y2,sg,s,b) for sg,l,u,y,y2,t,d,mm in packets(X)]
@cache
def loss(w,k,X,p,r,s,b):
 a,c=J(X,p)
 return rd(weight(w,k,s)+b*min(s,F(95,100))*s**4*(a+c*r))
def test(row,S,T,v=None):
 x,X,p,w,k=(F(i,1000) for i in row)
 S=F(S,100);T=F(T,100); dx=(X+x)/2
 vals=[]
 b0,b1=F(1,10),F(15,100)
 rs=[F(j,10) for j in range(8) if F(j,10)<p]+[p]
 if v is None:rs.append(p-x);rs.sort()
 for r,R in zip(rs,rs[1:]):
  def vu(a,c):return min(v or 1,a*c if R<=p-x and v is None else (p-a)*(p-c)) if v is None else F(v,1000)
  pts=list(product([x,X],[r,R]))
  sigs=list(product([S,T],[b0,b1]))
  Xp=M1(X,dx,(r+R)/2,vu(dx,(r+R)/2))
  U=M2(X,2*S*T/(S+T),(b0+b1)/2)
  W1=[];W2=[];aa=0
  for (sg,l,u,y,y2,t,d,mm),(A0,Q0),T0 in zip(packets(X),Xp,U):
   B0=A0+T0
   D=mm*explow(B0)//max(Q0,1)
   W1.append((D,2*Z+B0,Q0))
   aa+=D*dn(y2/2)
  assert S<1 or aa>Z**2*9//10
  for a,c in pts:
   P=M1(X,a,c,vu(a,c))
   B=sum(D*(h-i-(-(-j*Z//q))) for (D,h,q),(i,j) in zip(W1,P))
   for s,b in sigs:
    val=B-sum(D*u for (D,h,q),u in zip(W1,M2(X,s,b)))-Z*loss(w,k,X,p,c,s,b)
    vals.append(val)
 return min(vals)*10000//Z**2
rows=[(152,180,565,700,920),(180,200,585,685,860),(200,220,604,655,840),(220,240,622,605,900),(240,270,647,545,890),(270,300,670,505,900),(300,325,688,455,870),(325,350,705,455,870),(350,365,715,409,800),(365,380,725,409,800)]
bd=[88,95,98,100,103,110,120,130,140,145,150,155,160,170]

bd=[80,88,95,98,100,101,102,103,104,105,106,108,110,115,120]
for row in rows[:2]:
 print(row[1],*[test(row,a,c) for a,c in zip(bd,bd[1:])])
bd=[170,175,180,185,187,189,190,195,200]
for row in rows[6:]:
 print(row[1],*[test(row,a,c) for a,c in zip(bd,bd[1:])])
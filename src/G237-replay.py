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
def Q(x,r,v,y,o,center):
 w=F(267622 if y<0 else 267620,10**6)
 c=F(529857 if y<0 else 529859,10**6)*y;d=F(898713 if y<0 else 898715,10**6)*y
 h=lambda t:(1+t*x)*max(0,(1+t*x)*(1+t*r)-v*t*t)
 D=sum(k*l for k,l in zip(weights(o,*center),[h(c),h(d)]))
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
 def g(y):return F('.33')*F('.73')**2*(max(0,y-F('.18'))/F('.55'))**3
 p=min(p,F(73,100)); return g(x)/x**2,((g(p)/p-g(x)/x)/(p-x)-g(x)/x**2)/p
@cache
def tilt(y,y2,sg,s,b):return rd(y2/(2*s*s)+sg*b*y/s)
@cache
def packets(X):
 h=F(1,20);out=[]
 for sg in (1,-1):
  for j in range(100):
   l=j*h;u=(j+1)*h
   if sg<0 and X*u>F(96,100):break
   mass=(u**5-l**5)/5
   y=(u**6-l**6)/(6*mass); y2=(u**7-l**7)/(7*mass)
   a=(y-l)/h
   out.append((sg,sg*l,sg*u,y,y2,a.numerator,a.denominator,dn(mass*(F('.69626') if sg>0 else F('.44414')))))
 return out
@cache
def M1(X,x,r,v,center):
 out=[]
 for sg,l,u,y,y2,t,d,mm in packets(X):
  out.append((-(-A(x,l)*(d-t)-A(x,u)*t)//d,-(-Q(x,r,v,l,(l+u)/2,center)*(d-t)-Q(x,r,v,u,(l+u)/2,center)*t)//d))
 return out
@cache
def M2(X,s,b):
 return [tilt(y,y2,sg,s,b) for sg,l,u,y,y2,t,d,mm in packets(X)]
@cache
def loss(w,k,X,p,r,s,b):
 a,c=J(X,p)
 return rd(b*(min(F('1.225'),F('.477')+F('.55')*s))*s**4*(a+c*r)+s**4*F('.875')**2*b**2/(1-b*s*X)**2/(1-b*s*p))
def test(row,S,T,v=None,high=False):
 x,X,p,w,k=(F(i,1000) for i in row)
 S=F(S,100);T=F(T,100); dx=(X+x)/2
 vals=[]
 b0,b1=F('.25083'),F('.25342')
 rs=[F(j,10) for j in range(8) if F(j,10)<p]+[p]
 rs.append(p-x);rs.sort()
 for r,R in zip(rs,rs[1:]):
  def vu(a,c):return a*c if R<=p-x else (p-a)*(p-c)
  pts=list(product([x,X],[r,R]))
  sigs=list(product([S,T],[b0,b1]))
  center=(dx,(r+R)/2,vu(dx,(r+R)/2)*(F(1) if high else F('.65')))
  Xp=M1(X,*center,center)
  U=M2(X,2*S*T/(S+T),(b0+b1)/2)
  W1=[];W2=[];aa=0
  for (sg,l,u,y,y2,t,d,mm),(A0,Q0),T0 in zip(packets(X),Xp,U):
   B0=A0+T0
   Q0=max(Q0,Z//75)
   D=mm*explow(B0)//Q0
   W1.append((D,2*Z+B0,Q0))
   aa+=D*dn(y2/2)
  assert aa>(54 if S>=1 else 0)*Z**2//100
  for a,c in pts:
   P=M1(X,a,c,vu(a,c)*(F('.65') if v is None else (F(1) if high else F(0))),center)
   B=sum(D*(h-i-(-(-j*Z//q))) for (D,h,q),(i,j) in zip(W1,P))
   for s,b in sigs:
    val=B-sum(D*u for (D,h,q),u in zip(W1,M2(X,s,b)))-Z*loss(w,k,X,p,c,s,b)
    vals.append((s,val/s**3))
 return tuple(min(v for s,v in vals if s==t)*10000//Z**2 for t in [S,T])






rows={}
for l,r,p in [(140,250,569),(250,300,623)]:
 for lo,hiS in ((114,118),(118,127),(127,136),(136,145),(145,155),(155,167),(167,180)):
  XX=list(zip(*(test([l,r,p,0,0],lo,hiS,v,hi) for v in (None,0) for hi in (False,True))))
  pair=[min(rr) for rr in XX];print(r,lo,hiS,*pair,flush=True)
  rows[(lo,hiS)]=[min(y,z) for y,z in zip(pair,rows.get((lo,hiS),pair))]
import sympy as S
R=S.Rational;s=S.Symbol('s');t=s
from math import comb
def given(P,l,r):
 P=S.Poly(P.subs(t,R(l)+t*(R(r)-R(l))),t);n=P.degree()
 return min(sum(P.nth(j)*R(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1))
q=s*s;H=(1+s)*(s-1)**2
w=R('1.61')+R('2.38')*(q-1)+R('3.8')*H
for (i,j),(a,b) in rows.items():
 A=R(i,100);B=R(j,100)
 mu=R('.16')-R('.20')*(s-R('1.14')) if i<155 else R('.312')*(R('1.8')-s)
 R0=(A**4*(B-t)*a+B**4*(t-A)*b)/(10000*(B-A))-s**4*mu
 for W,c in [(2*q+7*H,R('.04675')),(w,R('.16675'))]:
  E=given((R0+c*q*s**4)*W-s**6,A,B)
  assert E>0
  print(i,float(E),end=' ')
  mu1=R('.247') if i<136 else R('.247')-R('.50')*(s-R('1.36')) if i<155 else R('.608')*(R('1.8')-s)
  K=R('.873')**2 if i<136 else R('.720')**2
  E=given((R0+c*q*s**4+(mu-mu1)*s**4)*W-(K if W!=w else 1)*s**6,A,B)
  print(float(E));assert E>0
h=R('1.28')-R('.35')*s*(1-s/8)
b=R('.25342')
E=(R('.027')+R('.088')*(s-R('1.14')))*(1-b*R('.30')*s)**2*(1-b*R('.623')*s)-s*b*b*(s*h*h-R('.875')**2)
assert given(E,'1.14','1.8')>0
print('pressure',float(given(E,'1.14','1.8')))
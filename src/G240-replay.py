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
 return rd(b*(min(F('1.225'),F('.477')+F('.55')*s))*s**4*((a+c*r)*(1-γ)+γ*F('.33')*F('.73')**2/F('.55')**3*(r+X-F('.54')))+s**4*F('.875')**2*b**2/(1-b*s*X)**2*(1+b*s*r/(1-b*s*p)))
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






out=[]
for γ in [F(0)]:
 loss.cache_clear()
 for l,r,p in [(300,320,634),(320,340,651),(340,360,670),(360,380,687)]:
  x=F(r,1000);R=F(p,1000)
  assert 46*(x-R**3)**2<(1-R**2)**3
  for lo,hiS in ((114,118),(118,125),(125,131),(131,136),(136,141),(141,146),(146,151),(151,155),(155,161),(161,167),(167,173),(173,180)):
   XX=list(zip(*(test([l,r,p,0,0],lo,hiS,v,hi) for v in (None,0) for hi in (False,True))))
   out.append((l,r,lo,hiS,*[min(rr) for rr in XX]));print(*out[-1],flush=True)
import sympy as S
R=S.Rational;s=S.Symbol('s');t=s
from math import comb
def given(P,l,r):
 P=S.Poly(P.subs(s,R(l)+s*(R(r)-R(l))),s);n=P.degree()
 return min(sum(P.nth(j)*R(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1))
q=s*s;H=(1+s)*(s-1)**2
w=R('1.61')+R('2.38')*(q-1)+R('3.8')*H

t=s-R('1.14')
def d(s):return R('.030')+R('.12')*(s-R('1.14'))
b=R('.25342')
h=R('1.28')-R('.35')*s*(1-s/8)
print('slope',float(given(d(s)*(1-b*R('.38')*s)**2*(1-b*R('.69')*s)-s*b*b*(s*h*h-R('.875')**2),'1.14','1.8')))
for l,r,i,j,a,v in out:
 A=R(i,100);B=R(j,100);x=R(l,1000)
 D=R('.559')-R('1.01')*t+R('.162')*t*t+(R('.38')-x)*R('.45')*int(r<=360) if i<155 else R('.165')-R('.94')*(s-R('1.55'))
 E=given((A**4*(B-s)*a+B**4*(s-A)*v)/(10000*(B-A))-s**4*D,A,B)
 print(r,i,float(E));assert E>0
for L,H in [('1.14','1.55'),('1.55','1.8')]:
 t=s-R('1.14')
 if L=='1.14':
  a=R('.559')-R('1.01')*t+R('.162')*t*t+R('.04675')*q-d(s)
  h=R('.125')+R('.15')*t
  b0=[a*(2*q+7*(1+s)*(s-1)**2)-R('.61')**2*q,a-R('.31')+R('.34')*t]
 else:
  a=R('.165')-R('.94')*(s-R('1.55'))+R('.04675')*q
  h=R('.18')+R('.05')*(s-R('1.55'))
  b0=[a-R('.025'),R('.025')*(2*q+7*(1+s)*(s-1)**2)-R('.314')**2*q,(R('.025')+R('.12')*q)*w-q]
 for e in b0+[((R('1.28')-R('.35')*s*(1-s/8)-h)**10*s**7-R('.89')**10)]:
  mn=given(e,L,H);print('arm',L,float(mn));assert mn>0

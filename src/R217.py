from fractions import Fraction as F
from math import comb
Q=10**35
def cast(x):return x if isinstance(x,I) else I(x)
class I:
 __slots__=("l","h")
 def __init__(s,x,y=None):
  s.l=F(x)*Q//1;s.h=-((-F(y if y!=None else x)*Q)//1)
 def __neg__(s):return raw(-s.h,-s.l)
 def __add__(s,o):
  o=cast(o);return raw(s.l+o.l,s.h+o.h)
 __radd__=__add__
 def __sub__(s,o):return s+-cast(o)
 def __rsub__(s,o):return cast(o)+-s
 def __mul__(s,o):
  t=cast(o)
  a=s.l*t.l;b=s.l*t.h;c=s.h*t.l;d=s.h*t.h
  return raw(min(a,b,c,d)//Q,-(-max(a,b,c,d)//Q))
 __rmul__=__mul__
 def __truediv__(s,o):
  t=cast(o);assert t.l>0
  return s*raw(Q*Q//t.h,-(-Q*Q//t.l))
 def __rtruediv__(s,o):return cast(o)/s
 def __repr__(s):return f"({s.l/Q:.13f},{s.h/Q:.13f})"
 def __pow__(s,n):
  if n==2:return raw(0 if s.l*s.h<=0 else min(s.l**2,s.h**2)//Q,-(-max(s.l**2,s.h**2)//Q))
  if n==1:return s
  if n==0:return I(1)
  return s**(n//2)*s**(n//2)*s**(n%2) if n>0 else 1/(s**(-n))
def raw(l,h):
 s=I.__new__(I);s.l=l;s.h=h;return s

from math import factorial,isqrt
def rt(x):return raw(isqrt(x.l*Q),isqrt(x.h*Q)+1)
def gamma(j):
 # Gamma(j/2)
 p=I("3.14159265358979323846264338327950288","3.14159265358979323846264338327950289")
 if j==1:return rt(p)
 if j==2:return I(1)
 return gamma(j-2)*(j-2)/2
b0=I('.2698'); b=I('.26824','.27140')
ga0=I('.2698216515','.2698216516')
ga=I('.26982090','.26982166')
def anchor(n):
 R=(b0+rt(b0**2+4*n))/2
 mn=rt(I(2))*gamma(n+2)/gamma(n+1)
 c=R**n/rt(I(2)**(n-1))/gamma(n+1)
 z=-R**2/2
 rho=c*I(*[sum(F(zz,Q)**j/factorial(j) for j in range(128+k)) for k,zz in enumerate([z.l,z.h])])
 def upper(i,h):
  a=S=I(1)
  for j in range(1,81):
   a*=R**2/(i+2*j)
   S+=a
  assert (R**2*4).h<(i+162)*Q
  return 1-h*R*raw(S.l,(S+a/3).h)/i
 p=upper(n+1,rho)
 W=mn*(upper(n+2,rho*R/mn)-p)/rho
 return p,rho,W,mn
def inside(z,a,b):
 print(z,a,b)
 assert z.l>=I(a).h and z.h<=I(b).l
X={i:anchor(i) for i in (13,14)}
p,rho=X[13][0]-X[14][0],X[13][1]-X[14][1]
print(X)
for k in (13,14):
 inside(X[k][0],".4480",".4490");inside(X[k][1],".5570",".5574")
inside(p,'.00090788','.00090789');inside(rho,'.00024496','.00024497')
inside(rho/p,'.2698216515','.2698216516')
inside(X[14][1]+(rho/p)*(I('.5')-X[14][0]),'.5710873446','.5710873447')
v=rt(b*b+52);u=rt(b*b+56)
dp=(1+b/v)/2*I('.000244','.000246')+2*b*I('.556','.558')/(v*u*(u+v))
inside(dp,'.000500','.000510')
inside(dp/I('.000907','.000909'),'.55','.563')
inside((1+b/u)/2*I('.556','.558')+I('.55','.563')*I('.050','.053'),'.30','.32')
class J:
 def __init__(s,*items):s.c=tuple(cast(x) for x in items)+(I(0),)*(4-len(items))
 def __getitem__(s,i):return s.c[i]
 def __neg__(s):return J(*(-x for x in s))
 def __add__(s,o):return J(*(x+y for x,y in zip(s,jet(o))))
 __radd__=__add__
 def __sub__(s,o):return s+-jet(o)
 def __rsub__(s,o):return jet(o)+-s
 def __mul__(s,o):
  t=jet(o)
  return J(*(sum(s[i]*t[k-i] for i in range(k+1)) for k in range(4)))
 __rmul__=__mul__
 def __truediv__(s,o):
  t=jet(o);a=[]
  for k in range(4):a.append((s[k]-sum(a[j]*t[k-j] for j in range(k)))/t[0])
  return J(*a)
 def __rtruediv__(s,o):return jet(o)/s
 def root(s):
  a=[rt(s[0])]
  for k in range(1,4):a.append((s[k]-sum(a[j]*a[k-j] for j in range(1,k)))/(2*a[0]))
  return J(*a)
def jet(x):return x if isinstance(x,J) else J(x)
def calc(BB,g,n,y):
 b=J(BB,1);R=(b+(b*b+4*n).root())/2
 _,_,w,m=X[n]
 W=[w if BB is b0 else w+I('-.0001','.0001')]
 Rp=J(R[1],2*R[2],3*R[3])
 for k in range(3):W.append((Rp*(b*J(*W)+m-R))[k]/(k+1))
 if BB is not b0:inside(W[1],'-0.05','.05')
 d=4*R*(J(m)+J(*W)*g-(2*R*n+R*R*g)/(n+R*R))
 S=rt(I(n));s=J(S)/R;v=b/S;B=b*b*y
 h=J('1.28')-s*I('.155')-s*s*I('.235')
 p=s*s*(J('.128')-s*I('.024')+s*s*I('.1039'))
 e=J('.27')+(1-B).root()*I('.22');f=J('.27')+s*I('.22')
 D0=h*h/(s*s)+p-1+(2*s*(e*e-f*f)-B*e*I('.44')+v*s*f*I('.44'))/(2*s+v)
 return d,(d-1-D0)/(s*s)
gap=1/rt(I(13))-1/rt(I(14))
for y,ga in [(y,g) for y in (I('.5'),I(1)) for g in (I('.26982090'),I('.26982166'))]:
 V=[]
 for N in (14,13):
  s,d=calc(b0,ga,N,y);u,e=calc(b,ga,N,y)
  v=b-b0
  D=d[0]+d[1]*v+d[2]*(v**2)+e[3]*(v**3)
  print("D",N,D,"slope",d[1],d[2],e[3],"d",s[0],s[1],s[2],u[3])
  if N==13:inside(D+I(".08")/rt(I(N)),"-.067205","-.058796")
  if N==13:
   inside(D,"-.089393","-.080984")
   inside(D-I(".035")*(I(".30")-1/rt(I(N))),"-.090186","-.081777")
  V.append((D,d,e,s,u))
 z,t=V
 c=(z[1]-t[1])/gap
 slope=c[0]+c[1]*v+c[2]*(v**2)+(z[2][3]-t[2][3])*(v**3)/gap
 print('slope',slope,'c',(slope-I('.08'))*gap)
 deriv=(z[3]-t[3])/gap
 inside(deriv[0]+deriv[1]*v+deriv[2]*(v**2)+(z[4][3]-t[4][3])*(v**3)/gap,"-.061348","-.059644")
 inside(slope,".360631",".366251")
 inside((slope-I(".08"))*gap,".0028312",".0028880")

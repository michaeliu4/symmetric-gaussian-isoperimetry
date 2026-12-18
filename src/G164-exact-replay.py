import sympy as S
from sympy import Rational as R,Poly
from math import comb,lcm
import numpy as np
b,x,t=S.symbols('b x t')
from functools import cache
@cache
def bintrans(n,l,r):
 l=R(l)
 if r==None:r1=R(1)
 else:r1=R(r)-l
 m=lcm(l.q,r1.q)
 h=lcm(*(comb(n,i) for i in range(n+1)))
 mat=np.empty((n+1,n+1),object)
 for j in range(n+1):
  for i in range(n+1):
   m0=int(l*m);m1=int(r1*m)
   mat[j,i]=sum(comb(i,k)*m0**(i-k)*m1**k*m**(n-i)*comb(j,k)*(h//comb(n,k)) for k in range(min(j,i)+1)) if r!=None else (comb(i,j)*m0**(i-j)*m**(n-i+j)*h if i>=j else 0)
 return mat,h*m**n
def bounds(poly,vars,degs,steps):
 p=Poly(poly,*vars).clear_denoms(convert=True)
 a=np.zeros(tuple(1+i for i in degs),dtype=object)
 for e,v in p[1].terms():a[e]=int(v)
 for i,(n,s) in enumerate(zip(degs,steps)):
  M,k=bintrans(n,*s); a=np.moveaxis(np.tensordot(M,a,axes=(1,i)),0,i)
  if not i:div=int(p[0])
  div*=int(k)
 
 
 return int(a.min())/div






s=t;q=s*s;p=1+q
e=R('.628'); c=R('.01042');eps=R('.0021');b=R('.010'); shift=R('.00050')
L=[0,'.2','.35','.5','.65','.8','.9','.95',1,'1.0055','1.08','1.16','1.3','1.65','1.95','2.3','2.6',3,'3.5',4]
d=[119,210,318,367,423,440,454,474,480,339,333,320,305,296,234,209,151,100,80,0]
v=[47,87,133,158,198,224,250,250,250]+[628]*11
def fields():
 h0=R('.9272'); f0=e;P0=1-h0*h0
 for j in list(range(7,-1,-1))+list(range(8,len(L))):
  if j==8:h0=R('.9272'); f0=e;P0=1-h0*h0
  l=R(L[j]); r=None if j==len(L)-1 else R(L[j+1]);o=r if j<8 else l;n=l if j<8 else r
  m=R(d[j],1000);u=R(v[j],1000)
  h=h0-m*(s-o); f=f0+u*(s-o)
  P=P0+(m*m+u*u)*(s-o)+c*m*m*(q-o*o)/2
  yield l,r,m,u,h,f,P
  if n!=None:h0=h.subs(s,n);f0=f.subs(s,n);P0=P.subs(s,n)
def low(z,l,r):return float(bounds(S.expand(z),[s],[S.degree(z,s)],[(l,r)]))
checks1=[];checks2=[];checks3=[];checks4=[]
def sign(l,r,m,u,h,f,P):
 M=R('.013') if l<R('1.65') else R('.018') if l<R('1.95') else R('.0228')
 U=(1-q)*(h*h-f*f+e*e+s*P)+4-M*(1+s)*(s-1)**2
 nu=(1+q)*U**2-32
 if l==1 or r==1:nu=S.cancel(nu/(s-1)**2)
 wt=R('.0032')+R('.104')*q-R('.022')*q*q
 cost=s*(R('.007')+R('.62')*wt+R('.581')*s*wt.diff(s))
 ramp=[l]+[R(k) for k in ['.43','.73'] if r and l<R(k)<r]+[r]
 pmin=min(low(P-shift-cost-R('.005')*(R(0) if l1<R('.43') else (s-R('.43'))/R('.30') if l1<R('.73') else R(1)),l1,r1) for l1,r1 in zip(ramp,ramp[1:])) if l<1 else 1
 Nr=(M-(R('.00285') if l>=R('2.3') else 0)-eps)*(1+s)*(s-1)**2-R('6.2')*b*b-eps*(1+s)*(b*b/4+b*(s-1)*int(bool(l>=1)))
 aq=(1 if l>=1 else -1)*(q-1)
 N=Nr-aq*(shift*s+R('.00017'))
 J=R('.046')*b*s**3+aq*c*s*h*h+b*s*(R('1.042')*h*h+s*(P+shift))
 checks1.append(low(nu,l,r));checks2.append(pmin)
 assert U.subs(s,l)>0
 if l>=R('2.3'):
  checks3.append(low(N-J,l,r));return
 
 # F>=1.35 (s<=.27), F>=1.5-.5s on [.27,2]
 cuts=[l]+[R(k) for k in ['.27','.37','.42','.75','1.22','1.25','1.4','1.55','1.82','2','2.1','2.25','2.29'] if l<R(k)<r]+[r]
 for lo,hi in zip(cuts,cuts[1:]):
  Fl=R('1.35') if lo<R('.27') else R('1.5')-s/2 if lo<2 else R('.56')
  ap=4*Fl*q*q*(R('.84')*p-q)*R('.53')
  if lo<R('.75') or lo>=R('1.3'): x0=0
  else:x0=R('.15')
  def gains(v,x,u):
   U=N*p**3;V=J*p**3
   if lo>=R('2.1'):return [low(N-J-(R('.00285')*(1+s)*(s-1)**2 if lo>=R('2.29') else 0),lo,hi)]
   if lo==0:return [low(N-J-R('.03')*q*q,lo,hi)]
   signs=[U-V*x+v*x*x,2*v*x-V] if x>0 and lo>=R('.27') else [4*v*U-V**2]
   return [low(z,lo,hi) for z in signs]
  checks3.extend(gains(ap,x0,1))
  if hi<=1:checks3.extend(gains(ap-R('.12')*q**2*p**3,R('.50'),1))
  if lo>=R('.75') and hi<=R('1.3'):
   J1=J-R('.046')*b*s**3
   N1=N+R('6.2')*b*b
   A=Fl*(3*s**4*p-R(10,3)*s**6)-R('.042')*p**3
   B=J1*p**3+b*4*s**3*(R(2,3)-Fl)*p
   D=N1*p**3-(b*b*(R('1.004')*p-R('1.72'))*p**2 if lo>=R('.9') else b*b*R('.054')*p**3)
   x0=R('.04')
   checks4.extend(low(Y,lo,hi) for Y in [A,B,A*x0*x0-B*x0+D,2*A*x0-B])
for a in fields():sign(*a)

for u in [checks1,checks2,checks3,checks4]:
 print('signs',len(u),min(u));assert min(u)>0
z=t;d=(1-z*z)**2/(2*(1+z*z));s=2*z/(1-z*z);p=((1+z*z)/(1-z*z))**2;r=S.symbols('r');F=r*(1-z*z)/(1+z*z);q=s*s
f=[F*(-3*q*q/(4*p**2)+5*q**3/(6*p**3)),s**3*(R(2,3)-F)/p**2,(F/2-1)/p]
def D(g):return S.cancel(g.diff(z)*d)
def L0(g):return p*D(g)/s+g
def L1(g):return -q*D(D(g))/p-2*s*D(g)/p**2
def L2(g):return (q-1)*D(g)/p+2*s*g/p**2
def L3(g):return g/p
L=[L1,L2,L3]
for i in range(3):assert S.cancel(L0(f[i])+L[i](F-1))==0
for i in range(5):
 Y=sum(L[j](f[i-j]) for j in range(3) if i-j in range(3))
 c=[R('.4'),R('.8'),R('1.2'),R('.8'),R('.4')][i]
 for sign in [-1,1]:
  A=S.cancel((sign*Y+c)*(1+z*z)**14)
  for val in [R('1.4142'),R('1.4143')]:
   P=A.subs(r,val)
   v=min(float(bounds(P,[z],[S.degree(P,z)],[(R(j,4),R(j+1,4))])) for j in range(4))
   print(i,sign,val,v);assert v>0

# R174 adapted from R217/218: axis chord verification with integer outward bounds only.
import numpy as np
from fractions import Fraction as F
from itertools import product
from functools import cache
from math import comb
L=27300000
def q(a):
 f=F(str(a))*L
 assert f.denominator==1
 return int(f)
def rr(a):
 if isinstance(a,tuple):return a
 if isinstance(a,(int,float)):x=q(a)
 else:x=a
 return (x,x)
def inv1(t):
 l,h=t;assert np.all(l>0)
 return L*L//h,-(-L*L//l)
def op(a,b):
 for t in (a,b):
  assert int(np.min(t[0]))>=-10**17 and int(np.max(t[1]))<=10**17
 return a[0]+b[0],a[1]+b[1]
def neg(a):return (-a[1],-a[0])
def mul(a,b):
 l,h=a;u,v=b
 # check signed multiplication before every product
 def mag(x,y):return max(abs(int(np.min(x))),abs(int(np.max(y))))
 if mag(l,h)*mag(u,v)>=9*10**18:
  assert mag(l,h)*mag(u,v)<10**16*L
  a,b,c,d=[np.asarray(t).astype(object) for t in (l,h,u,v)]
  ax=np.stack(np.broadcast_arrays(a*c,a*d,b*c,b*d))
  return np.asarray(np.min(ax,axis=0)//L,dtype=np.int64),np.asarray(-(-np.max(ax,axis=0)//L),dtype=np.int64)
 A=l*u;B=l*v;C=h*u;D=h*v
 return np.minimum(np.minimum(A,B),np.minimum(C,D))//L,-(-np.maximum(np.maximum(A,B),np.maximum(C,D))//L)
def twice(a):return op(a,a)
def zero(a):return np.minimum(a[0],0),np.maximum(a[1],0)
def deriv(x,y,m):
 # intersect derivative with zero if branch-boundary crosses
 return tuple(np.where(x,0,np.where(y,np.minimum(a,0) if j==0 else np.maximum(a,0),a)) for j,a in enumerate(m))
def join(c,u,v):return tuple(np.where(c,p,q) for p,q in zip(u,v))
class R:
 def __init__(self,x,d=None,h=None):
  self.v=rr(x);self.d=d;self.h=h
 def __add__(self,y):
  if not isinstance(y,R):y=R(y)
  if self.d is None:return R(op(self.v,y.v),y.d,y.h)
  if y.d is None:return R(op(self.v,y.v),self.d,self.h)
  return R(op(self.v,y.v),op(self.d,y.d),op(self.h,y.h))
 __radd__=__add__
 def __neg__(self):
  if self.d is None:return R(neg(self.v))
  return R(neg(self.v),neg(self.d),neg(self.h))
 def __sub__(self,y):return self+(-y)
 def __rsub__(self,y):return y+(-self)
 def __mul__(self,y):
  if not isinstance(y,R):y=R(y)
  if self.d is None:
   if y.d is None:return R(mul(self.v,y.v))
   return R(mul(self.v,y.v),mul(self.v,y.d),mul(self.v,y.h))
  if y.d is None:return y*self
  return R(mul(self.v,y.v),op(mul(self.d,y.v),mul(self.v,y.d)),op(op(mul(self.h,y.v),mul(self.v,y.h)),twice(mul(self.d,y.d))))
 __rmul__=__mul__
 def unary(self,v,a,b):
  if self.d is None:return R(v)
  return R(v,mul(a,self.d),op(mul(a,self.h),mul(b,mul(self.d,self.d))))
 def inv(self):
  v=inv1(self.v)
  if self.d is None:return R(v)
  d=mul(v,v);return self.unary(v,neg(d),twice(mul(v,d)))
 def __truediv__(self,b):return self*(b if isinstance(b,R) else R(b)).inv()
 def __rtruediv__(self,b):return b*self.inv()
 def __pow__(self,n):
  if n==0:return R(1)
  if n==1:return self
  if n&1:return self*self**(n-1)
  x=self**(n//2)
  return x*x
 def cap(self,C):
  l,h=self.v
  v=(np.minimum(l,q(C)),np.minimum(h,q(C)))
  if self.d is None:return R(v)
  t=l>=q(C);r=h>q(C)
  return R(v,deriv(t,r,self.d),deriv(t,r,self.h))
 def pos(self):return -(-self).cap(0)
def choose(c,x,y):
 if not isinstance(x,R):x=R(x)
 if not isinstance(y,R):y=R(y)
 v=join(c,x.v,y.v)
 if x.d is None and y.d is None:return R(v)
 t=(0,0)
 return R(v,join(c,x.d or t,y.d or t),join(c,x.h or t,y.h or t))
def cn(l,h,cnt):
 if cnt is None:return R((l,h))
 t=np.eye(5,dtype=np.int64)[:,cnt,None]*L
 return R((l,h),(t,t),(0,0))
@cache
def rat(v,p,n):
 v=int(v)
 if p>=0:a=v**p*L**n;b=L**p
 else:a=L**(n-p);b=v**(-p)
 assert a>0
 r=int(L*(v/L)**(p/n))
 while r**n*b>a:r-=1
 while (r+1)**n*b<=a:r+=1
 return r
def pw(x,p,n):
 l,h=x.v
 def pr(a):return np.array([rat(int(i),p,n) for i in np.atleast_1d(a)],dtype=np.int64)
 y=R(0);v=(pr(l if p>0 else h),pr(h if p>0 else l)+1)
 if x.d is None:return R(v)
 u=R(v)*R(p)/n/R(x.v)
 return x.unary(v,u.v,(u*(p-n)/n/R(x.v)).v)
def ex(x):
 f=R(1)
 for i in range(10,0,-1):f=R(1)+f*R(x.v)/i
 assert np.all(x.v[0]>=0) and np.all(x.v[1]<=q(.71))
 v=f.v[0],f.v[1]+1
 return x.unary(v,v,v)
def root(x,y):
 # x principal cube moment, y reciprocal; return outward root
 lo=q(.64)+x*0;hi=q(.91)+x*0
 assert np.all(x>=q(.50)) and np.all(x<=q(.74))
 assert np.all(y<=q(.40))
 while np.max(hi-lo)>1:
  p=(lo+hi)//2
  # sign of (p^3-x)(1-yp)+y(1-p^2)^2
  a=p.astype(object)
  t=(a**3-x.astype(object)*L**2)*(L**2-y*a)+y*(L**2-a*a)**2
  lo=np.where(t<=0,p,lo);hi=np.where(t>0,p,hi)
 return lo
def spike(x,y):
 # T increasing in x decreasing in y
 l,h=x.v;i,j=y.v
 T=R((root(l,j),root(h,i)+1))
 if x.d is None:return T
 Z=R(y.v)*(1-T*T)/(1-R(y.v)*T)
 inv=((3*T-Z)*(T-Z)).inv().v
 Q=y*(1-T*T)**2/(1-y*T)
 d=mul(inv,op(x.d,neg(Q.d)))
 T.d=d;T.h=(0,0)
 B=T**3+y*(1-T*T)**2/(1-y*T)
 T.h=neg(mul(inv,B.h))
 return T

import json,sys
with open(sys.argv[1] if len(sys.argv)>1 else "G198c-data.md","r") as fp:
 dat=json.load(fp)

def dirv(a):
 n=len(a)-1
 return [n*(y-x) for x,y in zip(a,a[1:])]
def top(a,n=2):
 if not n:return max(a)
 size=len(a)
 lo=[a[0]];hi=[a[-1]]
 while len(a)>1:
  a=[(p+r)/2 for p,r in zip(a,a[1:])]
  lo.append(a[0]);hi.append(a[-1])
 return max(top(lo,n-1),top(hi[::-1],n-1))
def caps(left):
 D=10**13
 def p(t,i,j):return [F(a,D) for a in dat[t][i][j][0 if left else 1]]
 def dx(a,b,c,h):return top([(x-2*y+z)*h for x,y,z in zip(a,b,c)])
 X=max(dx(p(t,i,j),p(t,i+1,j),p(t,i+2,j),F(20)*F(50,9)**2) for i,j,t in product(range(4),range(5),range(2)))
 B=max(dx(p(t,i,j),p(t,i,j+1),p(t,i,j+2),F(40000,3)) for i,j,t in product(range(6),range(3),range(2)))
 def ds(a):
  if left:return top(dirv(dirv(a)))
  n=20;pp=dirv(a);dd=dirv(pp)+[0]
  return top([(dd[k]*(n-1-k)/(n-1)-2*pp[k])*F(comb(n-1,k),4*comb(n+2,k)) for k in range(n)]+[0]*3)
 S=max(ds(p(t,i,j)) for i,j,t in product(range(6),range(5),range(2)))
 print(left,float(X),float(B),float(S))
 assert (X<=32 and B<=3 and S<=50) if left else (X<=1 and B<=1 and S<=0)
for e in [True,False]:caps(e)
@cache
def fh(x,b,s):
 x,b,s=int(x),int(b),int(s)
 Y=x-q(.50);d=q(.18);W=b-q(.22);e=q(.03)
 if s<=L:u=s;z=L;k=0
 else:u=s-L;z=s+L;k=1
 def B(n,a,h):return [comb(n,i)*a**i*(h-a)**(n-i) for i in range(n+1)]
 y=B(5,Y,d);w=B(4,W,e);v=B(20,u,z)
 t=min(sum(y[i]*sum(w[j]*sum(a*b for a,b in zip(v,r[k])) for j,r in enumerate(row)) for i,row in enumerate(vv)) for vv in dat)
 return t*L//(10**13*d**5*e**4*z**20)

def field(box,sig,cur):
 # box rows x,z,a,b,s. sig collects branch choices.
 x,z,a,b,s=[cn(t,u,i if cur else None) for i,(t,u) in enumerate(zip(*box))]
 X,af,bf,sl,sh,zl,ah=sig
 left=sh<=L
 m=R(.51185)
 M=R(np.select([af>=q(r) for r in [0.2475,0.245,0.2425,0.24,0.2375,0.235,0.2325,0.23,0.2275,0.225,0.2225,0.22,0.2175,0.215,0.2125,0.21,0.2075,0.205,0.20125,0.2,0.195,0.19]],[q(r) for r in [0.987,1.0165,1.046,1.0755,1.105,1.1345,1.153,1.171,1.189,1.207,1.229,1.2425,1.256,1.2721,1.2816,1.2911,1.3028,1.3077,1.3151,1.3195,1.3251,1.3301]],q(1.330)))
 C=a/z;T=spike(x,C);R0=C*(1-T*T)/(1-C*T)
 V=(T-x)*(x-R0)
 g=(.111+.30*T)*T*T
 J=T*(T-x)*g
 B=b*a;p=s*z+B
 fL=.27+.22*s+.12*choose(sh<=q(.7),1-s/.70,0)+.35*choose(sl>=q(1.015),s-1.015,0)+.08*choose(sl>=q(1.18),s-1.18,0)
 fH=.390+.67*s+.065*choose(sl>=q(1.18),s-1.18,0)
 hH=1.28-.35*(s-.125*s*s)
 S=s.cap(1) # only when value only; use choice for derivatives
 S=choose(left,s,1)
 t=choose(left,1,s)
 hL=choose(left,1.28-.155*s-.235*s*s,.89*pw(t,-7,10))
 I=R(1.06)*R(.623)**2/1.58
 base=pw(t,9,50)
 rhs=(.2079+I)*base-I*pw(t,-7,5)+(R(.22)**2+.0065)*(s*s-base)/1.82
 for d,dt in [(1.015,R(.57)**2-R(.22)**2),(1.18,R(.65)**2-R(.57)**2)]:
  rhs+=dt*choose(sl>=q(d),s*s-base*pw(R(d),91,50),0)/1.82
 P0=choose(left,s*s*(.128+.010*s+.0699*s*s+.034*s*(s-1)),rhs)
 delta=s*s+b*x*s-1
 v=b*b;D=-((1+v+R(.5)*v*v)*(1.139*v-.2156*B+.878*v*v-.00001)+.08*(.25-b)+.00175)
 beta=(z-.25)/.71
 r=beta**2*(1+(.18+.4*beta+.3*beta**4)*(1-beta))
 P=r*P0+(1-r)*(R(.67)**2*s*s+(R(.735)**2-R(.67)**2)*s*choose(sl>=q(1.18),s-1.18,0)+R(.35)**2*s*(s-.125*s*s))-(.20-.08*r**5)*r*(1-r)*s*S
 h=r*hL+(1-r)*hH;f=r*fL+(1-r)*fH
 fb=choose(left,.110,.1078);fb2=choose(left,.98,.9658)
 e=(s*s-1)*(f*f-R(.49)**2+B*fb)+fb2*B*(f-.49)+2*(f-m*p).pos()**2+R(.2156)*B*(p-1)**2
 w=R(.10);th=R(.30)
 t2=2/(1+s*s)
 W=w*choose(left,s**4*t2**2*pw(t2,1,2),ex(th*(1-1/(t*t)))/t)
 N=.19*(x-b)**2
 gap=.003*(1+s)*((s-1)**2+(-b*x*(1-s)+R(.25)*b*b*x*x).pos())
 cost=N+gap+.02*choose(left,0,(s-1)**4)+choose(left,.0011,0)+.083*s*choose(sl>=q(1.95),s-(4-x)/3,0)
 val=e-cost-2.40*b*s**3*(.96-z)*(x*z-a)-b*s**3*R(1.225)*J-W*V
 val-=h*h*(s*s-1+b*s**3*choose(sl>=q(1.95),x/(1-b),(x+b*s*V/((1-b*s*T)*(1-b*s*R0)))/(1-b*s*x)))
 val-=delta*P+r*S*S*(-.075*delta+(delta*(D+.075)).pos())
 val-=choose(left,.0256*r*(1-s*s),0)
 val+=.027*choose(sl>=q(1.55),.37,choose(sl>=q(1.18),s-1.18,0))*choose(z.v[0]>=q(.60),1,0)*(p*(s*s-1)+B)
 # support angle
 u=choose(sl>=10*L//13,s,1).inv()
 mu=((x*z-a)*z/(M-z*z)).cap(.43)
 A=x-.50;G=C-.20;D=u-.65;C1=mu-.35
 k=1.546-2.553*A+.599*C1+.515*G-2.123*D-1.947*A*C1-1.243*A*G+6.304*A*D+1.89*C1*G+1.232*C1*D-.666*G*D
 k=choose(sl>=20*L//21,k,choose(sl>=10*L//13,.29+.7*(1.30-u),0))
 k+=choose((X<=q(.545))&(af>=q(.18))&(ah<=q(.22))&(zl>=q(.85))&(sl>=q(1.40))&(sh<=q(1.90)),.036,0)
 val+=(k*u+.03475*s**4)*mu*(x-C)
 # Alternative legendre and weighted Gauss prices
 GL=s**4*mu*(x-C)
 GH=s**4*V
 Q=choose(left,1,s*s)
 H=choose(left,0,(s-1)**2*(s+1))
 I2=s*s
 denom=28-.0625/(.00288*(1+s))
 slope=R(.07143)
 w1=1.574*I2+.566*(I2-1)+4.05*H
 long=I2*(x-b)**2/denom
 phi=R(.100)
 cleg=(28-(1.639*I2+1.063*(I2-1)+5.7*H)).pos()*R(.026)**2-(R(.052)-R(1)/28)*GL
 pr=(21-(1.662*I2+.803*(I2-1)+5.67*H)).pos()*R(.035)**2-(R(.072)-R(1)/21)*GL
 cleg+=(pr-cleg).pos()+long
 pos=choose((sl>=q(1.18))&(sh<=q(1.90)),cleg,(.0165-.016*(s-1)).pos()+long)
 weighted=GH/(2*Q+7*H+22*GH*1.43/(M-z*z))-.012*GL
 alt=pos+(weighted-pos).pos()+gap+.083*s*choose(sl>=q(1.95),s-(4-x)/3,0)
 val+=choose(left,0,cost+W*V-alt)
 if cur:
  xx,zz,aa,bb,ss=val.h[1]
  return np.maximum(np.stack((xx+pick(left,32,1),zz,aa,bb+pick(left,3,1),ss+pick(left,50,0))),0)
 return val.v[0]+np.fromiter((fh(x1,b1,s1) for x1,b1,s1 in zip(box[0][0],box[0][3],box[0][4])),dtype=np.int64)
def pick(t,m,n):return np.where(t,q(m),q(n))

def init():
 v=[[.50,.545,.61,.68],[.65,.76,.85,.884],[.11,.18,0.19,0.195,0.2,0.20125,0.205,0.2075,0.21,0.2125,0.215,0.2175,0.22,0.2225,0.225,0.2275,0.23,0.2325,0.235,0.2375,0.24,0.2425,0.245,0.2475,.25],[.22,.246],[0,.7,F(10,13),F(20,21),1,1.015,1.18,1.40,1.55,1.70,1.90,1.95,2.2,2.5]]
 return np.array([[tuple(map(q,row)) for row in p] for p in product(*(zip(r,r[1:]) for r in v))],dtype=np.int64).transpose(2,1,0)
def prune(t):
 lo,hi=t
 x,z,a,b,s=lo;X,Z,A,B,S=hi
 hi[0]=np.minimum(X,q(.605)+125*(q(.80)-z)//100+1)
 hi[1]=np.minimum(Z,q(.80)+100*(q(.605)-x)//125+1)
 ZZ=q(.8775)+40*(q(.5005)-x-55*np.maximum(q(.20)-A,0)//100)//53
 hi[1]=np.minimum(Z,np.maximum(q(.82),ZZ+1))
 hi[0]=np.minimum(X,np.where(z>=q(.82),q(.5005)+53*(q(.8775)-z)//40-55*np.maximum(q(.20)-A,0)//100+1,X))
 hi[2]=np.minimum(A,B)
 lo[2]=np.maximum(a,np.maximum(q(.20)+x-q(.605)+(-125)*(q(.80)-z)//100,b//2))
 lo[3]=np.maximum(b,a)
 return t[:,:,np.all(lo<=hi,axis=0)]
def bounds(T):
 lo,hi=T
 x,z,a,b,s=lo;X,Z,A,B,S=hi
 sig=(X,a,b,s,S,z,A)
 cur=field(T,sig,True)
 sz=hi-lo
 assert int(np.max(cur))*int(np.max((sz*sz+L-1)//L))<9*10**18
 err=-(-(cur*(-(-(sz*sz)//L)))//(8*L))
 # minimum at vertices minus axis-curvature errors
 corners=np.array(list(product([0,1],repeat=5)))
 inputs=T[corners,np.arange(5)].transpose(1,0,2).reshape(5,-1)
 spec=tuple(np.tile(v,32) for v in sig)
 v=field((inputs,inputs),spec,False).reshape(32,-1)
 return np.min(v,axis=0),err
def loop(T):
 count=0;mx=10**9;passcnt=0
 for n in range(45):
  T=prune(T)
  nb=T.shape[2];count+=nb
  if not nb:break
  results=[bounds(T[:,:,k:k+750]) for k in range(0,nb,750)]
  v=np.concatenate([r[0] for r in results]);err=np.concatenate([r[1] for r in results],axis=1)
  f=v<=np.sum(err,axis=0)
  if np.sum(~f):mx=min(mx,int(np.min((v-np.sum(err,axis=0))[~f])))
  passcnt+=np.sum(~f)
  print(n,nb,np.sum(f),mx,flush=True)
  if n>25 or nb>=25000:
   print('fail',T[:,:,np.argmin(v-np.sum(err,axis=0))]/L,float(np.min(v-np.sum(err,axis=0)))/L);assert False
  U=T[:,:,f];V=U.copy()
  ind=np.argmax(err[:,f],axis=0)
  ids=np.arange(U.shape[2])
  U[0,ind,ids]=V[1,ind,ids]=(U[0,ind,ids]+U[1,ind,ids])//2
  T=np.concatenate([U,V],axis=2)
 assert T.shape[2]==0 and mx>0
 print('checked, terminal, minimum',count,passcnt,mx)
loop(init())

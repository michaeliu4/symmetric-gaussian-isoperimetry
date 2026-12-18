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
 lo=q(.62)+x*0;hi=q(.86)+x*0
 assert np.all(x>=q(.38)) and np.all(x<=q(.62))
 assert np.all(y<=q(.30))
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
with open(sys.argv[1] if len(sys.argv)>1 else "G186b-data.md","r") as fp:
 dat=json.load(fp)

def dirv(a):
 n=len(a)-1
 return [n*(y-x) for x,y in zip(a,a[1:])]
def caps(left):
 D=10**13
 def p(t,i,j):return [F(a,D) for a in dat[t][i][j][0 if left else 1]]
 def dx(a,b,c,h):return max((x-2*y+z)*h for x,y,z in zip(a,b,c))
 X=max(dx(p(t,i,j),p(t,i+1,j),p(t,i+2,j),F(20)*F(25,3)**2) for i,j,t in product(range(4),range(5),range(2)))
 B=max(dx(p(t,i,j),p(t,i,j+1),p(t,i,j+2),30000) for i,j,t in product(range(6),range(3),range(2)))
 def ds(a):
  if left:return max(dirv(dirv(a)))
  n=20;pp=dirv(a);dd=dirv(pp)+[0]
  return max([(dd[k]*(n-1-k)/(n-1)-2*pp[k])*F(comb(n-1,k),4*comb(n+2,k)) for k in range(n)]+[0]*3)
 S=max(ds(p(t,i,j)) for i,j,t in product(range(6),range(5),range(2)))
 assert X<F('1.421') and B<F('.772' if left else '.59') and S<=F('5.87' if left else '0')
 print(left,float(X),float(B),float(S))
for e in [True,False]:caps(e)
@cache
def fh(x,b,s):
 x,b,s=int(x),int(b),int(s)
 Y=x-q(.38);d=q(.12);W=b-q(.20);e=q(.02)
 if s<=L:u=s;z=L;k=0
 else:u=s-L;z=s+L;k=1
 def B(n,a,h):return [comb(n,i)*a**i*(h-a)**(n-i) for i in range(n+1)]
 y=B(5,Y,d);w=B(4,W,e);v=B(20,u,z)
 t=min(sum(y[i]*sum(w[j]*sum(a*b for a,b in zip(v,r[k])) for j,r in enumerate(row)) for i,row in enumerate(vv)) for vv in dat)
 return t*L//(10**13*d**5*e**4*z**20)

def field(box,sig,cur):
 # box rows x,z,a,b,s. sig collects branch choices.
 x,z,a,b,s=[cn(t,u,i if cur else None) for i,(t,u) in enumerate(zip(*box))]
 X,af,bf,sl,sh=sig
 left=sh<=L
 m=R(.510)
 M=R(np.select([af>=q(r) for r in [.216,.21,.205,.20,.195,.19,.185,.18]],[q(r) for r in [1.01,1.092,1.153,1.201,1.242,1.278,1.297,1.317]],q(1.330)))
 C=a/z;V=R(4)/27;J=.36*V
 B=b*a;p=s*z+B
 fL=.27+.22*s+.075*choose(sh<=q(.7),1-s/.70,0)+.35*choose(sl>=q(1.015),s-1.015,0)+.08*choose(sl>=q(1.18),s-1.18,0)
 fH=.345+.735*s
 hH=1.28-.32*(s-.11*s*s)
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
 v=b*b;D=-((1+v+R(.5)*v*v)*(1.139*v-.2156*B+.878*v*v-.00001)+.10*(.224-b)+.00405)
 beta=(z-.22)/.74
 r=beta**2*(1+(.18+.4*beta+.3*beta**4)*(1-beta))
 P=r*P0+(1-r)*(R(.735)**2*s*s+R(.32)**2*s*(s-.11*s*s))-(.20-.08*r**5)*r*(1-r)*s*S
 h=r*hL+(1-r)*hH;f=r*fL+(1-r)*fH
 fb=choose(left,.110,.1078);fb2=choose(left,.98,.969)
 e=(s*s-1)*(f*f-R(.49)**2+B*fb)+fb2*B*(f-.49)-.00006+2*(f-m*p).pos()**2
 w=R(np.select([X<=q(k) for k in [.40,.45,.50]],[q(k) for k in [.36,.33,.31]],q(.10)))
 th=R(np.select([X<=q(k) for k in [.45,.50]],[q(k) for k in [.70,.65]],q(.30)))
 t2=2/(1+s*s)
 W=w*choose(left,s**4*t2**2*pw(t2,1,2),ex(th*(1-1/(t*t)))/t)
 N=choose(X<=q(.50),.135,.19)*(x-b)**2
 gap=.003*(1+s)*((s-1)**2+(-b*x*(1-s)+R(.25)*b*b*x*x).pos())
 cost=N+gap+.02*choose(left,0,(s-1)**4)+choose(sh<=q(.90),.0009,0)
 val=e-cost-2.40*b*s**3*(.96-z)*(x*z-a)-b*s**3*choose(sh<=q(.95),s,.95)*J-W*V
 val-=h*h*(s*s-1+b*s**3*x/(1-b*s*.794))
 val-=delta*P+r*S*S*(-.063*delta+(delta*(D+.063)).pos())
 if cur:
  xx,zz,aa,bb,ss=val.h[1]
  return np.maximum(np.stack((xx+q(1.421),zz,aa,bb+pick(left,.772,.59),ss+pick(left,5.87,0))),0)
 return val.v[0]+np.fromiter((fh(x1,b1,s1) for x1,b1,s1 in zip(box[0][0],box[0][3],box[0][4])),dtype=np.int64)
def pick(t,m,n):return np.where(t,q(m),q(n))

def init():
 v=[[.38,.40,.45,.5],[.22,.74],[.10,.22],[.20,.22],[0,.7,F(10,13),.90,.95,F(20,21),1,1.015,1.18,1.45,1.7,2.5]]
 return np.array([[tuple(map(q,row)) for row in p] for p in product(*(zip(r,r[1:]) for r in v))],dtype=np.int64).transpose(2,1,0)
def prune(t):
 lo,hi=t
 x,z,a,b,s=lo;X,Z,A,B,S=hi
 hi[0]=np.minimum(X,q(.58)+126*(q(.80)-z)//100+1)
 hi[1]=np.minimum(Z,q(.80)+100*(q(.58)-x)//126+1)
 hi[2]=np.minimum(A,B)
 lo[2]=np.maximum(a,b//2)
 lo[3]=np.maximum(b,a)
 return t[:,:,np.all(lo<=hi,axis=0)]
def bounds(T):
 lo,hi=T
 x,z,a,b,s=lo;X,Z,A,B,S=hi
 sig=(X,a,b,s,S)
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
  assert n<28 and nb<25000
  U=T[:,:,f];V=U.copy()
  ind=np.argmax(err[:,f],axis=0)
  ids=np.arange(U.shape[2])
  U[0,ind,ids]=V[1,ind,ids]=(U[0,ind,ids]+U[1,ind,ids])//2
  T=np.concatenate([U,V],axis=2)
 assert T.shape[2]==0 and mx>0
 print('checked, terminal, minimum',count,passcnt,mx)
loop(init())

def field(box,sig,cur):
 # box rows x,z,a,b,s. sig collects branch choices.
 x,z,a,b,s=[cn(t,u,i if cur else None) for i,(t,u) in enumerate(zip(*box))]
 X,af,bf,sl,sh=sig
 left=sh<=L
 m=R(np.select([af>=q(r) for r in [.213,.205,.193,.177]],[q(r) for r in [.5058,.507,.5082,.5090]],q(.510)))
 M=R(np.select([af>=q(r) for r in [0.219,0.217,0.215,0.213,0.211,0.209,0.207,0.205,0.203,0.201,0.199,0.197,0.195,0.193,0.191,0.189,0.187,0.185,0.183,0.181,0.179,0.177]],[q(r) for r in [1.024,1.024,1.024,1.053,1.08,1.105,1.129,1.153,1.176,1.193,1.209,1.226,1.242,1.259,1.274,1.282,1.29,1.297,1.305,1.313,1.32,1.328]],q(1.330)))
 C=a/z;T=spike(x,C);R0=C*(1-T*T)/(1-C*T)
 V=(T-x)*(x-R0)
 g=choose(X<=q(.45),R(.33)*R(.73)**2*((T-.24)/.49)**3,.36*T*T)
 J=T*(T-x)*g
 B=b*a;p=s*z+B
 fL=.27+.22*s+.075*choose(sh<=q(.7),1-s/.70,0)+.35*choose(sl>=q(1.015),s-1.015,0)+.08*choose(sl>=q(1.18),s-1.18,0)
 fH=.345+.735*s
 hH=1.28-.32*(s-.11*s*s)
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
 v=b*b;D=-((1+v+R(.5)*v*v)*(1.139*v-.2156*B+.878*v*v-.00001)+.10*(.224-b)+.00405)
 beta=(z-.22)/.74
 r=beta**2*(1+(.18+.4*beta+.3*beta**4)*(1-beta))
 P=r*P0+(1-r)*(R(.735)**2*s*s+R(.32)**2*s*(s-.11*s*s))-(.20-.08*r**5)*r*(1-r)*s*S
 h=r*hL+(1-r)*hH;f=r*fL+(1-r)*fH
 fb=choose(left,.110,.1078);fb2=choose(left,.98,.969)
 e=(s*s-1)*(f*f-R(.49)**2+B*fb)+fb2*B*(f-.49)+2*(f-m*p).pos()**2+R(.2156)*B*(p-1)**2
 w=R(np.select([X<=q(k) for k in [.40,.45,.50]],[q(k) for k in [.36,.33,.31]],q(.10)))
 th=R(np.select([X<=q(k) for k in [.45,.50]],[q(k) for k in [.70,.65]],q(.30)))
 t2=2/(1+s*s)
 W=w*choose(left,s**4*t2**2*pw(t2,1,2),ex(th*(1-1/(t*t)))/t)
 N=choose(X<=q(.50),.135,.19)*(x-b)**2
 gap=.003*(1+s)*((s-1)**2+(-b*x*(1-s)+R(.25)*b*b*x*x).pos())
 cost=N+gap+.02*choose(left,0,(s-1)**4)+choose(sh<=q(.90),.0009,0)
 val=e-cost-2.40*b*s**3*(.96-z)*(x*z-a)-b*s**3*choose(sh<=q(.95),s,.95)*J-W*V
 val-=h*h*(s*s-1+b*s**3*(x+b*s*V/((1-b*s*T)*(1-b*s*R0)))/(1-b*s*x))
 val-=delta*P+r*S*S*(-.063*delta+(delta*(D+.063)).pos())
 # support angle
 u=choose(sl>=10*L//13,s,1).inv()
 mu=((x*z-a)*z/(M-z*z)).cap(.43)
 A=x-.40;G=C-.18;D=u-.65;C1=mu-.4
 k=1.837-3.270*A+1.540*C1+1.052*G-2.619*D-4.752*A*C1-5.585*A*G+5.719*A*D+5.783*C1*G+2.225*C1*D-2.476*G*D
 k=choose(sl>=20*L//21,k,choose(sl>=10*L//13,.37+.9*(1.30-u),0))
 val+=(k*u+.03475*s**4)*mu*(x-C)
 # Alternative legendre and weighted Gauss prices
 GL=s**4*mu*(x-C)
 GH=s**4*V
 Q=choose(left,1,s*s)
 H=choose(left,0,(s-1)**2*(s+1))
 pos=((.0165-.016*(s-1)).pos()+s*s*(x-b)**2/(28-.05/(.00288*(1+s))))
 weighted=GH/(2*Q+7*H+22*GH)-.012*GL
 alt=pos+(weighted-pos).pos()+gap
 val+=choose(left,0,cost+W*V-alt)
 if cur:
  xx,zz,aa,bb,ss=val.h[1]
  return np.maximum(np.stack((xx+q(1.421),zz,aa,bb+pick(left,.772,.59),ss+pick(left,5.87,0))),0)
 return val.v[0]+np.fromiter((fh(x1,b1,s1) for x1,b1,s1 in zip(box[0][0],box[0][3],box[0][4])),dtype=np.int64)
def pick(t,m,n):return np.where(t,q(m),q(n))

def init():
 v=[[.38,.40,.45,.5],[.74,.96],[.10,0.177,0.179,0.181,0.183,0.185,0.187,0.189,0.191,0.193,0.195,0.197,0.199,0.201,0.203,0.205,0.207,0.209,0.211,0.213,0.215,0.217,0.219,.22],[.20,.22],[0,.7,F(10,13),.90,.95,F(20,21),1,1.015,1.18,1.45,1.7,2.5]]
 return np.array([[tuple(map(q,row)) for row in p] for p in product(*(zip(r,r[1:]) for r in v))],dtype=np.int64).transpose(2,1,0)
def prune(t):
 lo,hi=t
 x,z,a,b,s=lo;X,Z,A,B,S=hi
 hi[0]=np.minimum(X,q(.58)+126*(q(.80)-z)//100+1)
 hi[1]=np.minimum(Z,q(.80)+100*(q(.58)-x)//126+1)
 hi[2]=np.minimum(A,B)
 lo[2]=np.maximum(a,np.maximum(q(.176)+x-q(.58)+(-126)*(q(.80)-z)//100,b//2))
 lo[3]=np.maximum(b,a)
 return t[:,:,np.all(lo<=hi,axis=0)]
def bounds(T):
 lo,hi=T
 x,z,a,b,s=lo;X,Z,A,B,S=hi
 sig=(X,a,b,s,S)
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
  assert n<28 and nb<25000
  U=T[:,:,f];V=U.copy()
  ind=np.argmax(err[:,f],axis=0)
  ids=np.arange(U.shape[2])
  U[0,ind,ids]=V[1,ind,ids]=(U[0,ind,ids]+U[1,ind,ids])//2
  T=np.concatenate([U,V],axis=2)
 assert T.shape[2]==0 and mx>0
 print('checked, terminal, minimum',count,passcnt,mx)
loop(init())

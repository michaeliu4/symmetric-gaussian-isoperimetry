# R181a adapted from R217/218: axis chord verification with integer outward bounds only.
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
 lo=q(.60)+x*0;hi=q(.86)+x*0
 assert np.all(x>=q(.38)) and np.all(x<=q(.62))
 assert np.all(y<=q(.32))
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

import sys,json
dat=json.load(open(sys.argv[1]))
branches=set(map(int,sys.argv[2:])) or set(range(5))


def dirv(a):
 n=len(a)-1
 return [n*(y-x) for x,y in zip(a,a[1:])]
def caps(left):
 D=10**13
 def p(t,i,j):return [F(a,D) for a in dat[t][i][j][0 if left else 1]]
 def dx(a,b,c,h):return max((x-2*y+z)*h for x,y,z in zip(a,b,c))
 X=max(dx(p(t,i,j),p(t,i+1,j),p(t,i+2,j),F(20)*F(25,3)**2) for i,j,t in product(range(4),range(5),range(2)))
 B=max(dx(p(t,i,j),p(t,i,j+1),p(t,i,j+2),F(40000,3)) for i,j,t in product(range(6),range(3),range(2)))
 def ds(a):
  if left:return max(dirv(dirv(a)))
  n=20;pp=dirv(a);dd=dirv(pp)+[0]
  return max([(dd[k]*(n-1-k)/(n-1)-2*pp[k])*F(comb(n-1,k),4*comb(n+2,k)) for k in range(n)]+[0]*3)
 S=max(ds(p(t,i,j)) for i,j,t in product(range(6),range(5),range(2)))

 assert X<F('1.421') and B<F('.80' if left else '.59') and S<=F('5.95' if left else '0')
 print(left,float(X),float(B),float(S))
for e in [True,False]:caps(e)
@cache
def fh(x,b,s):
 x,b,s=int(x),int(b),int(s)
 Y=x-q(.38);d=q(.12);W=b-q(.22);e=q(.03)
 if s<=L:u=s;z=L;k=0
 else:u=s-L;z=s+L;k=1
 def B(n,a,h):return [comb(n,i)*a**i*(h-a)**(n-i) for i in range(n+1)]
 y=B(5,Y,d);w=B(4,W,e);v=B(20,u,z)
 t=min(sum(y[i]*sum(w[j]*sum(a*b for a,b in zip(v,r[k])) for j,r in enumerate(row)) for i,row in enumerate(vv)) for vv in dat)
 return t*L//(10**13*d**5*e**4*z**20)

def nupoly(s,sl,sh):
 # upper endpoints, with 1.44 onward
 return R(np.select([sh<=q(v) for v in [1,1.06,1.11,1.18,1.23,1.29,1.36]],[q(r) for r in [.984,1.032,1.054,1.079,1.130,1.175,1.208]],q(1.225)))
xg=[380,400,420,435,450,465,480,500]
ug=[400,500,560,600,640,670,700,740,790,860,920,980,1050,1180,1300,1480]
sg=[(L*1000+k-1)//k for k in ug]
tab=np.array([[[20346,20346,24507,28150],[16522,16522,21757,25004],[14636,14636,20227,23233],[13437,13437,19222,22051],[12309,12309,18262,20910],[11512,11512,17559,20069],[10753,10753,16868,19241],[9809,9809,15979,18167],[8722,8722,14905,16865],[7407,7407,13531,15153],[6408,6408,12376,13752],[5525,5525,11277,12429],[4566,4566,10037,10949],[3304,3304,8067,8579],[2373,2373,6499,6784],[1699,1699,4563,4563]],[[20827,20827,23873,27020],[16379,16379,21175,23997],[14801,14801,19687,22320],[13794,13794,18712,21203],[12640,12640,17785,20126],[11929,11929,17108,19335],[11216,11216,16444,18556],[10256,10256,15587,17549],[9181,9181,14551,16328],[7612,7612,13217,14732],[6701,6701,12128,13416],[5842,5842,11078,12170],[4951,4951,9894,10771],[3406,3406,8008,8523],[2572,2572,6484,6796],[1785,1785,4614,4641]],[[21019,21019,23310,26115],[16621,16621,20719,23105],[14803,14803,19254,21542],[13649,13649,18273,20512],[12543,12543,17382,19483],[11842,11842,16723,18739],[11160,11160,16083,18002],[10208,10208,15259,17049],[9181,9181,14265,15896],[7747,7747,12995,14373],[6751,6751,11953,13142],[5867,5867,10943,11967],[5196,5196,9802,10639],[3636,3636,8004,8462],[2673,2673,6502,6819],[1854,1854,4678,4730]],[[21171,21171,22834,25397],[16994,16994,20214,22532],[15326,15326,18810,20979],[14298,14298,17885,19954],[13162,13162,17012,18968],[12449,12449,16377,18247],[11727,11727,15756,17540],[10794,10794,14956,16628],[9727,9727,13995,15525],[8262,8262,12758,14090],[7294,7294,11762,12907],[6405,6405,10790,11776],[5446,5446,9688,10499],[3848,3848,7934,8439],[2941,2941,6484,6808],[1941,1941,4703,4773]],[[21245,21245,22194,24721],[17123,17123,19771,21918],[15466,15466,18397,20413],[14443,14443,17495,19422],[13319,13319,16643,18472],[12610,12610,16023,17778],[11873,11873,15418,17098],[10955,10955,14643,16223],[9892,9892,13714,15166],[8464,8464,12520,13793],[7503,7503,11556,12667],[6612,6612,10626,11582],[5642,5642,9562,10357],[4031,4031,7865,8376],[3109,3109,6456,6791],[2028,2028,4716,4811]],[[21262,21262,21724,24086],[17194,17194,19350,21338],[15551,15551,18004,19876],[14535,14535,17122,18917],[13425,13425,16289,17999],[12702,12702,15686,17330],[11974,11974,15099,16676],[11068,11068,14348,15834],[10017,10017,13448,14820],[8629,8629,12294,13505],[7679,7679,11362,12432],[6790,6790,10470,11391],[5814,5814,9442,10214],[4196,4196,7800,8310],[3261,3261,6430,6770],[2117,2117,4730,4844]],[[21075,21217,21075,23397],[17497,17497,18885,20708],[15703,15703,17567,19288],[14566,14566,16706,18357],[13501,13501,15898,17471],[12750,12750,15313,16828],[12034,12034,14744,16199],[11142,11142,14016,15391],[10108,10108,13146,14420],[8837,8837,12033,13163],[7857,7857,11133,12141],[6951,6951,10280,11151],[5978,5978,9288,10024],[4490,4490,7710,8204],[3419,3419,6376,6715],[2228,2228,4726,4851]],[[20788,20857,20788,22815],[17043,17043,18447,20052],[15332,15332,17309,18707],[14250,14250,16494,17836],[13209,13209,15697,16978],[12495,12495,15137,16372],[11806,11806,14589,15776],[10937,10937,13881,15002],[9940,9940,13043,14080],[8678,8678,11938,12856],[7740,7740,11079,11898],[6864,6864,10258,10961],[5939,5939,9323,9918],[4459,4459,7702,8114],[3419,3419,6448,6721],[2225,2225,4785,4896]]],dtype=np.int64)
def kaf(x,sl,sh,X,u,mu,C):
 i=np.searchsorted(np.array(xg)*L//1000,X,side='left')-1;i=np.clip(i,0,len(xg)-2)
 j=np.searchsorted(-np.array(sg),-sl,side='left')-1;j=np.clip(j,0,len(ug)-2)
 def col(array,index):
  return R(np.array(array,dtype=np.int64)[index]*(L//1000))
 p=(x-col(xg,i))/(col(xg,i+1)-col(xg,i))
 w=(u-col(ug,j))/(col(ug,j+1)-col(ug,j))
 w=w+R((110,110))*(1-w)
 v=(C.cap(.24)-.10)/.14
 h=(mu*(1-(C-.24).pos()/.26)).cap(.43)/.43
 def point(i,j,t):
  return R(tab[i,j,t]*(L//10000))
 def c(t):
  a=point(i,j,t);b=point(i+1,j,t);d=point(i,j+1,t);e=point(i+1,j+1,t)
  return a+(b-a)*p+(d-a)*w+(a+e-b-d)*p*w
 a,b,d,e=[c(t) for t in range(4)]
 return choose(sl>=sg[-1],a+(b-a)*v+(d-a)*h+(a+e-b-d)*v*h-.00004,0)

def field(box,sig,cur):
 # box rows x,z,a,b,s. sig collects branch choices.
 x,z,a,b,s=[cn(t,u,i if cur else None) for i,(t,u) in enumerate(zip(*box))]
 X,af,bf,sl,sh,zf=sig
 left=sh<=L
 m=R(np.select([af>=q(r) for r in [.222,.207,.199,.192]],[q(r) for r in [.5066,.5098,.5117,.5119]],q(.5123)))
 M=R(np.select([af>=q(r) for r in [.242,.239,.236,.233,.231,.229,.227,.225,.222,.219,.217,.215,.212,.209,.207,.205,.203,.201,.199,.198,.196,.194,.192]], [q(r) for r in [1.007,1.042,1.078,1.123,1.137,1.152,1.167,1.181,1.205,1.229,1.24,1.251,1.271,1.282,1.29,1.302,1.306,1.31,1.314,1.319,1.321,1.323,1.325]],q(1.330)))
 C=a/z;V=R(4)/27;J=.36*V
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
 v=b*b;D=-((1+v+R(.5)*v*v)*(1.139*v-.2156*B+.878*v*v-.00001)+-.08*b+.02175+choose(bf>=q(.24),.00079,.00055)+.0539*v*B+.009*v*B*R(.5)+.107*v**3)
 beta=choose(zf>=q(.96),1,(z-.25)/.71)
 r=beta**2*(1+(.18+.4*beta+.3*beta**4)*(1-beta))
 P=r*P0+(1-r)*(R(.67)**2*s*s+(R(.735)**2-R(.67)**2)*s*choose(sl>=q(1.18),s-1.18,0)+R(.35)**2*s*(s-.125*s*s))-(.20-.08*r**5)*r*(1-r)*s*S
 h=r*hL+(1-r)*hH;f=r*fL+(1-r)*fH
 fb=choose(left,.110,.1078);fb2=choose(left,.98,.965)
 e=(s*s-1)*(f*f-R(.49)**2+B*fb)+fb2*B*(f-.49)-.00012+2*(f-m*p).pos()**2
 w=R(np.select([X<=q(k) for k in [.40,.45,.50]],[q(k) for k in [.36,.33,.31]],q(.10)))
 th=R(np.select([X<=q(k) for k in [.45,.50]],[q(k) for k in [.70,.65]],q(.30)))
 t2=2/(1+s*s)
 W=w*choose(left,s**4*t2**2*pw(t2,1,2),ex(th*(1-1/(t*t)))/t)
 N=choose(X<=q(.50),.135,.19)*(x-b)**2
 gap=.003*(1+s)*((s-1)**2+(-b*x*(1-s)+R(.25)*b*b*x*x).pos())
 cost=N+gap+.02*choose(left,0,(s-1)**4)+choose(sh<=q(.94),.00093+2.56*choose(sl>=q(.90),.0001,choose(sl>=q(.84),.0015,choose(sl>=q(.76),.005,choose(sl>=q(.6),.0065,.010))))*(1-s*s),0)
 nu=nupoly(s,sl,sh)
 val=e-cost-2.40*b*s**3*choose(zf>=q(.96),0,.96-z)*(x*z-a)-b*s**3*nu*J-W*V
 val-=h*h*(s*s-1+b*s**3*x/(1-b*s*.794))
 val+=.027*choose(sl>=q(1.55),.37,choose(sl>=q(1.18),s-1.18,0))*choose(zf>=q(.60),1,0)*(p*(s*s-1)+B)
 val-=delta*P+r*S*S*(-.075*delta+(delta*(D+.075)).pos())
 if cur:
  xx,zz,aa,bb,ss=val.h[1]
  return np.maximum(np.stack((xx+q(1.421),zz,aa,bb+pick(left,.80,.59),ss+pick(left,5.95,0))),0)
 return val.v[0]+np.fromiter((fh(x1,b1,s1) for x1,b1,s1 in zip(box[0][0],box[0][3],box[0][4])),dtype=np.int64)
def pick(t,m,n):return np.where(t,q(m),q(n))

def init():
 v=[[.38,.40,.45,.5],[.25,.60,.77],[.11,.246],[.22,.24,.24568],[0,.7,F(10,13),.94,F(20,21),1,1.015,1.18,1.55,1.7,2.5]]
 return np.array([[tuple(map(q,row)) for row in p] for p in product(*(zip(r,r[1:]) for r in v))],dtype=np.int64).transpose(2,1,0)
def prune(t):
 lo,hi=t
 x,z,a,b,s=lo;X,Z,A,B,S=hi
 u=(70*np.maximum(0,a-q(.21402))+130*np.maximum(0,a-q(.23001)))//100+np.maximum(0,q(.196)-A)
 hi[0]=np.minimum(X,q(.6015)-u+131*(q(.80)-z)//100+1)
 hi[1]=np.minimum(Z,q(.80)+100*(q(.6015)-u-x)//131+1)
 hi[2]=np.minimum(A,(990*B+999)//1000)
 lo[2]=np.maximum(a,b//2)
 lo[3]=np.maximum(b,a)
 return t[:,:,np.all(lo<=hi,axis=0)]
def bounds(T):
 lo,hi=T
 x,z,a,b,s=lo;X,Z,A,B,S=hi
 sig=(X,a,b,s,S,z)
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
  assert n<30 and nb<50000
  U=T[:,:,f];V=U.copy()
  ind=np.argmax(err[:,f],axis=0)
  ids=np.arange(U.shape[2])
  U[0,ind,ids]=V[1,ind,ids]=(U[0,ind,ids]+U[1,ind,ids])//2
  T=np.concatenate([U,V],axis=2)
 assert T.shape[2]==0 and mx>0
 print('checked, terminal, minimum',count,passcnt,mx)



if 0 in branches:loop(init())
def field(box,sig,cur):
 # box rows x,z,a,b,s. sig collects branch choices.
 x,z,a,b,s=[cn(t,u,i if cur else None) for i,(t,u) in enumerate(zip(*box))]
 X,af,bf,sl,sh,zf=sig
 left=sh<=L
 m=R(np.select([af>=q(r) for r in [.222,.207,.199,.192]],[q(r) for r in [.5066,.5098,.5117,.5119]],q(.5123)))
 M=R(np.select([af>=q(r) for r in [.242,.239,.236,.233,.231,.229,.227,.225,.222,.219,.217,.215,.212,.209,.207,.205,.203,.201,.199,.198,.196,.194,.192]], [q(r) for r in [1.007,1.042,1.078,1.123,1.137,1.152,1.167,1.181,1.205,1.229,1.24,1.251,1.271,1.282,1.29,1.302,1.306,1.31,1.314,1.319,1.321,1.323,1.325]],q(1.330)))
 C=a/z;T=spike(x,C);R0=C*(1-T*T)/(1-C*T)
 V=(T-x)*(x-R0)
 g=choose(X<=q(.435),R(.33)*R(.73)**2*((T-.18)/.55)**3,(.33+.30*(T-.73))*T*T)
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
 v=b*b;D=-((1+v+R(.5)*v*v)*(1.139*v-.2156*B+.878*v*v-.00001)+-.08*b+.02175+choose(bf>=q(.24),.00079,.00055)+.0539*v*B+.009*v*B*R(.5)+.107*v**3)
 beta=choose(zf>=q(.96),1,(z-.25)/.71)
 r=beta**2*(1+(.18+.4*beta+.3*beta**4)*(1-beta))
 P=r*P0+(1-r)*(R(.67)**2*s*s+(R(.735)**2-R(.67)**2)*s*choose(sl>=q(1.18),s-1.18,0)+R(.35)**2*s*(s-.125*s*s))-(.20-.08*r**5)*r*(1-r)*s*S
 h=r*hL+(1-r)*hH;f=r*fL+(1-r)*fH
 fb=choose(left,.110,.1078);fb2=choose(left,.98,.965)
 e=(s*s-1)*(f*f-R(.49)**2+B*fb)+fb2*B*(f-.49)+2*(f-m*p).pos()**2+R(.2156)*B*(p-1)**2
 w=R(np.select([X<=q(k) for k in [.40,.45,.50]],[q(k) for k in [.36,.33,.31]],q(.10)))
 th=R(np.select([X<=q(k) for k in [.45,.50]],[q(k) for k in [.70,.65]],q(.30)))
 t2=2/(1+s*s)
 W=w*choose(left,s**4*t2**2*pw(t2,1,2),ex(th*(1-1/(t*t)))/t)
 N=choose(X<=q(.50),.135,.19)*(x-b)**2
 gap=.003*(1+s)*((s-1)**2+(-b*x*(1-s)+R(.25)*b*b*x*x).pos())
 cost=N+gap+.02*choose(left,0,(s-1)**4)+choose(sh<=q(.94),.00093+2.56*choose(sl>=q(.90),.0001,choose(sl>=q(.84),.0015,choose(sl>=q(.76),.005,choose(sl>=q(.6),.0065,.010))))*(1-s*s),0)
 nu=nupoly(s,sl,sh)
 val=e-2.40*b*s**3*choose(zf>=q(.96),0,.96-z)*(x*z-a)-b*s**3*nu*J
 val-=h*h*(s*s-1+b*s**3*(x+b*s*V/((1-b*s*T)*(1-b*s*R0)))/(1-b*s*x))
 val+=.027*choose(sl>=q(1.55),.37,choose(sl>=q(1.18),s-1.18,0))*choose(zf>=q(.60),1,0)*(p*(s*s-1)+B)
 val-=delta*P+r*S*S*(-.075*delta+(delta*(D+.075)).pos())
 # support angle
 u=choose(sl>=sg[-1],s,1).inv()
 mu=((x*z-a)*z/(M-z*z))
 k=kaf(x,sl,sh,X,u,mu,C)
 # price
 gg=R(np.select([sl>=q(w) for w in [2,1.78,1.65,1.55,1.44,1.36,1.29,1.23,1.11]],[q(t) for t in [.0054,.0091,.0115,.0135,.0157,.0172,.0186,.0196,.0215]],q(.02271)))*(M-z*z)
 ww=R(1.574)*s*s+.566*(s*s-1)+4.05*(s-1)**2*(1+s)
 tier=choose((sl>=q(1.11))&(sh<=sg[2]),.0016*(14-ww)-.04057*s**4*mu*(x-C),(.0165-.016*(s-1)).pos())
 for phi,amp,K,C0,H0 in [(.025,.018,1.594,.742,6.52),(.025,.022,1.620,1.062,8.15),(.04,.026,1.639,1.063,5.7),(.06,.035,1.662,.803,5.67)]:
  wj=K*s*s+C0*(s*s-1)+H0*(s-1)**2*(1+s)
  pj=R(amp)**2*(R(1)/(R(phi)+.012)-wj).pos()
  tier=tier+(pj-tier).pos()
 tier+=s*s*(x-b)**2/(28-.0625/(.00288*(1+s)))
 cost0=choose(left,cost,gap+tier+(gg-tier).pos())
 val-=cost0
 WH=k*u+.03475*s**4-choose(left,W,0)
 eta=b*s**3*nu*(g/(T*T))*(T*(T-x)/((T-R0)**2+.022))+h*h*b*b*s**4/((1-b*s*T)*(1-b*s*R0)**2)
 val+=WH*V-choose(sl>=sg[-1],((WH-eta)*(V-mu*(x-C))).pos(),0)
 if cur:
  xx,zz,aa,bb,ss=val.h[1]
  return np.maximum(np.stack((xx+q(1.421),zz,aa,bb+pick(left,.80,.59),ss+pick(left,5.95,0))),0)
 return val.v[0]+np.fromiter((fh(x1,b1,s1) for x1,b1,s1 in zip(box[0][0],box[0][3],box[0][4])),dtype=np.int64)
def pick(t,m,n):return np.where(t,q(m),q(n))

def init():
 v=[[F(y,1000) for y in xg],[.77,.96,.975],[.11,.165,.185,.192,.194,.196,.198,.199,.201,.203,.205,.207,.209,.212,.215,.217,.219,.222,.225,.227,.229,.231,.233,.236,.239,.242,.246],[.22,.24,.24568],sorted(set([F(k,L) for k in sg]+[F(str(u)) for u in [0,.33,.6,.7,.76,.84,.90,.94,1,1.015,1.06,1.11,1.18,1.23,1.29,1.36,1.44,1.55]]))]
 return np.array([[tuple(map(q,row)) for row in p] for p in product(*(zip(r,r[1:]) for r in v))],dtype=np.int64).transpose(2,1,0)
def prune(t):
 lo,hi=t
 x,z,a,b,s=lo;X,Z,A,B,S=hi
 u=(70*np.maximum(0,a-q(.21402))+130*np.maximum(0,a-q(.23001)))//100+np.maximum(0,q(.196)-A)
 hi[0]=np.minimum(X,q(.6015)-u+131*(q(.80)-z)//100+1)
 hi[1]=np.minimum(Z,q(.80)+100*(q(.6015)-u-x)//131+1)
 hi[2]=np.minimum(A,(990*B+999)//1000)
 lo[2]=np.maximum(a,np.maximum(q(.196)+x-q(.6015)+(-131)*(q(.80)-z)//100,b//2))
 lo[3]=np.maximum(b,a)
 return t[:,:,np.all(lo<=hi,axis=0)]
def bounds(T):
 lo,hi=T
 x,z,a,b,s=lo;X,Z,A,B,S=hi
 sig=(X,a,b,s,S,z)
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
  assert n<30 and nb<50000
  U=T[:,:,f];V=U.copy()
  ind=np.argmax(err[:,f],axis=0)
  ids=np.arange(U.shape[2])
  U[0,ind,ids]=V[1,ind,ids]=(U[0,ind,ids]+U[1,ind,ids])//2
  T=np.concatenate([U,V],axis=2)
 assert T.shape[2]==0 and mx>0
 print('checked, terminal, minimum',count,passcnt,mx)

for j,selector in enumerate([lambda T:T[0][2]<q(.187),lambda T:(T[0][2]>=q(.187)) & (T[0][2]<q(.203)),lambda T:(T[0][2]>=q(.203)) & (T[0][2]<q(.217)),lambda T:T[0][2]>=q(.217)],1):
 if j in branches:
  T=init(); loop(T[:,:,selector(T)])

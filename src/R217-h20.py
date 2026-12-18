# R217: axis chord verification with integer outward bounds only.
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
 assert mag(l,h)*mag(u,v)<9*10**18,(mag(l,h)/L,mag(u,v)/L)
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
 lo=q(.63)+x*0;hi=q(.86)+x*0
 assert np.all(x>=q(.38)) and np.all(x<=q(.62))
 assert np.all(y<=q(.272))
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

dat={"L": [[[-1652270000, -1652270000, -1621014457, -1557969026, -1464922793, -1340684446, -1203658330, -1029691344, -877887783, -697621187, -537445067, -373835055, -218486951, -69487757, 72481655], [3060000, 3060000, 3193295, 3025247, 9086449, -13485778, 52125646, -57141139, 73393981, -27837187, 26014461, 8725185, 11567348, 11045621, 10493590], [510000, 510000, 513865, 1113565, -4086769, 19836709, -44133304, 67017330, -62447251, 39721224, -13737870, 3636994, 593174, 699466, 678668]], [[-1652270000, -1652270000, -1621006132, -1558184749, -1461584868, -1349068380, -1173878632, -1053688617, -830273466, -698488514, -509421551, -352582720, -195060726, -45979996, 95636519], [3060000, 3060000, 3111878, 6005146, -15872171, 86823272, -176765841, 274736595, -233205044, 157508283, -39318686, 22743848, 12197693, 12201299, 11622799], [510000, 510000, 596438, -1848176, 21082330, -80343304, 185779334, -264204112, 245797406, -144472448, 53058645, -9034972, 1246553, 729017, 627773]], [[-1652270000, -1652270000, -1621015128, -1557709595, -1464149508, -1333011276, -1197764309, -996637887, -848706894, -651605147, -490068643, -322207181, -165623945, -16613849, 124318999], [3060000, 3060000, 3211502, 2292951, 16332426, -40553370, 116620498, -144097267, 155982702, -70057180, 44360159, 8854537, 14326639, 13450402, 12623844], [510000, 510000, 493846, 1936581, -11199382, 48071635, -108318171, 157814191, -143610302, 85455306, -29413394, 6245166, 344342, 559589, 538706]], [[-1652270000, -1652270000, -1621014529, -1557661297, -1462954266, -1330709972, -1189939753, -974261260, -819319361, -623737682, -455580106, -288509002, -131683250, 16532273, 156196749], [3060000, 3060000, 3181542, 3620360, 5059807, 5837939, 10954085, 10890639, 17091558, 13189418, 16645238, 15237138, 14999326, 14192659, 13245155], [510000, 510000, 525932, 614560, 352213, 1677338, -1447155, 4395893, -2828507, 3302774, -251129, 1001831, 666141, 656364, 628885]]], "R": [[[797298205, 4772441741, 9033853349, 13417975435, 17954138956, 22038577993, 26800027605, 30220115884, 34530171381, 37730540731, 41071080127, 43993880910], [115429490, 99972622, 52204198, 218094317, -785951863, 1768197341, -2842941491, 2718570870, -1984036489, 779637283, -248976269, 23575905], [7465348, 6883004, 23945873, -184933427, 771816235, -1821502394, 2762461460, -2805969475, 1902425963, -841582502, 214933834, -23575905]], [[1052001709, 5017264129, 9222307654, 13643186585, 17508783271, 23144403567, 24915371846, 31979460272, 33165748277, 38241187077, 40892677625, 44010180301], [127850789, 111652789, 140254013, -736290462, 3346874715, -8414682136, 12993492403, -13703009738, 9333034607, -4287302697, 1056808414, -117930629], [6905503, 4070671, -59360693, 759162334, -3328853317, 8262776555, -12954244557, 13468895843, -9341281104, 4179311981, -1085481185, 115336636]], [[1367508989, 5313628733, 9466951638, 13621654374, 18247803707, 21308711763, 27654294451, 28878767420, 35157835437, 37230221198, 41104327860, 43982820609], [138862284, 115718660, 34588003, 609718044, -2756157393, 6997969951, -11538270406, 12086297486, -8764260060, 3882929502, -1085932285, 110030362], [5925766, 5341042, 44260416, -566044087, 2643956487, -6850937729, 11060729881, -11803730653, 8390342938, -3855529425, 1012283423, -103486235]], [[1718164239, 5628769567, 9698841640, 13835718374, 17902341590, 22237353348, 25945073228, 30463006312, 33834768158, 37704080032, 40919568233, 43999120000], [145696705, 119166593, 80090086, -57742136, 342997175, -1104090443, 1570450177, -1964699789, 1227471613, -725951085, 120978468, -14732462], [6917735, 6148323, 1062856, 70887593, -321201182, 875585836, -1437983393, 1566530991, -1164548041, 561004254, -151011881, 10310741]]]}
def dirv(a):
 n=len(a)-1
 return [n*(y-x) for x,y in zip(a,a[1:])]
def split(a):
 if len(a)==1:return a,a
 m,n=split([(x+y)/2 for x,y in zip(a,a[1:])])
 return [a[0]]+m,n+[a[-1]]
def sub(a,d=4):
 if d==0:yield from a
 else:
  l,r=split(a)
  yield from sub(l,d-1);yield from sub(r,d-1)
def caps(e):
 v=dat[e];n=len(v[0][0])-1
 d=(1 if e=='L' else 11)*10**9
 def get(i,j):
  return [F(v[i][0][k],d)+F(v[i][1][k]*j,2*d)+F(v[i][2][k]*(j==2),d) for k in range(n+1)]
 def dx(a,b,c,h):return max(sub([(x-2*y+z)*h for x,y,z in zip(a,b,c)]))
 X=max(dx(get(i,j),get(i+1,j),get(i+2,j),F(6)*F(25,6)**2) for i in [0,1] for j in [0,1,2])
 B=max(dx(*[get(i,j) for j in range(3)],800) for i in range(4))
 def ds(a):
  if e=='L':return dirv(dirv(a))
  # (1-z)^3 /4 * ((1-z)g''-2g')
  pp=dirv(a);dd=dirv(pp)+[0]
  return [(dd[k]*(n-1-k)/(n-1)-2*pp[k])*F(comb(n-1,k),4*comb(n+2,k)) for k in range(n)]+[0]*3
 S=max(max(sub(ds(get(i,j)))) for i in range(4) for j in range(3))
 assert X<F("1.34") and B<F(".74" if e=="L" else "8.39") and S<=F("5.87" if e=="L" else "0")
 print(e,float(X),float(B),float(S))
for e in dat:caps(e)
@cache
def fh(x,b,s):
 x,b,s=int(x),int(b),int(s)
 y=x-q(.38);d=q(.24);w=b-q(.15);e=q(.05)
 if s<=L:v=dat['L'];u=s;z=L;d0=10**9
 else:v=dat['R'];u=s-L;z=s+L;d0=11*10**9
 n=len(v[0][0])-1
 Y=[comb(3,j)*y**j*(d-y)**(3-j) for j in range(4)]
 U=[comb(n,j)*u**j*(z-u)**(n-j) for j in range(n+1)]
 W=[e**2,e*w,w**2]
 j=sum(U[i]*sum(Y[k]*sum(W[r]*v[k][r][i] for r in range(3)) for k in range(4)) for i in range(n+1))
 return (j*L)//(d0*d**3*e**2*z**n)-q(.0003)

def field(box,sig,cur):
 # box rows x,z,a,b,s. sig collects branch choices.
 x,z,a,b,s=[cn(t,u,i if cur else None) for i,(t,u) in enumerate(zip(*box))]
 X,af,bf,sl,sh=sig
 left=sh<=L
 m=R(np.select([af>=q(r) for r in [.18,.176,.17,.168]],[q(r) for r in [.5068,.5089,.5115,.5123]],q(.5137)))
 M=R(np.select([af>=q(r) for r in [.18,.176,.17,.16,.155]],[q(r) for r in [1.213,1.251,1.277,1.300,1.310]],q(1.323)))
 C=a/z;T=spike(x,C);R0=C*(1-T*T)/(1-C*T)
 V=(T-x)*(x-R0)
 g=choose(X<=q(.45),R(.33)*R(.73)**2*((T-.24)/.49)**3,.36*T*T)
 J=T*(T-x)*g
 B=b*a;p=s*z+B
 fL=.27+.22*s+.075*choose(sh<=q(.7),1-s/.70,0)+.35*choose(sl>=q(1.015),s-1.015,0)+.08*choose(sl>=q(1.18),s-1.18,0)
 fH=.345+.735*s
 hH=1.28-.32*(s-.1*s*s)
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
 D= choose(bf>=q(.195),(-1.146*b*b+.218*a*b)/.963,(-1.131*b*b+.218*a*b)/.979)-.10*(.22-1.021*b)-.0064
 beta=(z-.20)/.76
 r=beta**2*(1+(.18+.4*beta+.3*beta**4)*(1-beta))
 P=r*P0+(1-r)*(R(.735)**2*s*s+R(.32)**2*s*(s-.10*s*s))-(.20-.08*r**5)*r*(1-r)*s*S
 h=r*hL+(1-r)*hH;f=r*fL+(1-r)*fH
 fb=choose(left,.110,.1078);fb2=choose(left,.98,.97)
 e=(s*s-1)*(f*f-R(.49)**2+B*fb)+fb2*B*(f-.49)+2*(f-m*p).pos()**2+R(.2156)*B*(p-1)**2
 w=R(np.select([X<=q(k) for k in [.40,.45,.50]],[q(k) for k in [.36,.33,.31]],q(.10)))
 th=R(np.select([X<=q(k) for k in [.45,.50]],[q(k) for k in [.70,.65]],q(.30)))
 t2=2/(1+s*s)
 W=w*choose(left,s**4*t2**2*pw(t2,1,2),ex(th*(1-1/(t*t)))/t)
 N=choose(X<=q(.50),.135,.19)*(x-b)**2
 gap=.003*(1+s)*((s-1)**2+(-b*x*(1-s)+R(.25)*b*b*x*x).pos())
 cost=N+gap+.02*choose(left,0,(s-1)**4)+.087*s*choose(sl>=q(2.45),s-2.45,0)
 val=e-cost-2.40*b*s**3*(.96-z)*(x*z-a)-b*s**3*choose(sh<=q(.95),s,.95)*J-W*V
 val-=h*h*(s*s-1+b*s**3*(x+b*s*V/((1-b*s*T)*(1-b*s*R0)))/(1-b*s*x))
 val-=delta*P+r*S*S*(-.056*delta+(delta*(D+.056)).pos())
 # support angle
 u=choose(sl>=10*L//13,s,1).inv()
 mu=((x*z-a)*z/(M-z*z)).cap(.43)
 A=x-.40;G=C-.18;D=u-.65;C1=mu-.4
 k=1.842-3.270*A+1.540*C1+1.052*G-2.619*D-4.752*A*C1-5.585*A*G+5.719*A*D+5.783*C1*G+2.225*C1*D-2.476*G*D
 k=choose(sl>=20*L//21,k,choose(sl>=10*L//13,.37+.9*(1.30-u),0))
 val+=k*mu*(x-C)*u
 if cur:
  xx,zz,aa,bb,ss=val.h[1]
  return np.maximum(np.stack((xx+q(1.34),zz,aa,bb+pick(left,.74,8.39),ss+pick(left,5.87,0))),0)
 return val.v[0]+np.fromiter((fh(x1,b1,s1) for x1,b1,s1 in zip(box[0][0],box[0][3],box[0][4])),dtype=np.int64)
def pick(t,m,n):return np.where(t,q(m),q(n))

def init():
 v=[[.38,.40,.45,.5,.62],[.74,.95],[.075,.155,.16,.168,.17,.176,.18,.2],[.15,.195,.2],[0,.7,F(10,13),.95,F(20,21),1,1.015,1.18,1.78,2.45,2.5]]
 return np.array([[tuple(map(q,row)) for row in p] for p in product(*(zip(r,r[1:]) for r in v))],dtype=np.int64).transpose(2,1,0)
def prune(t):
 lo,hi=t
 x,z,a,b,s=lo;X,Z,A,B,S=hi
 hi[0]=np.minimum(X,q(.56)+124*(q(.80)-z)//100+1)
 hi[1]=np.minimum(Z,q(.80)+100*(q(.56)-x)//124+1)
 hi[2]=np.minimum(A,B)
 lo[2]=np.maximum(a,np.maximum(q(.16)+x-q(.56)+(-124)*(q(.80)-z)//100,b//2))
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
  assert n<40 and nb<70000
  U=T[:,:,f];V=U.copy()
  ind=np.argmax(err[:,f],axis=0)
  ids=np.arange(U.shape[2])
  U[0,ind,ids]=V[1,ind,ids]=(U[0,ind,ids]+U[1,ind,ids])//2
  T=np.concatenate([U,V],axis=2)
 assert T.shape[2]==0 and mx>0
 print('checked, terminal, minimum',count,passcnt,mx)
loop(init())

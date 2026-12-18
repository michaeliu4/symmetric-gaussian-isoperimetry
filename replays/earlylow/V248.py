# V248, common graph on the middle support sector.
# Integer affine enclosures, same three variables L, p, B in every operation.
from functools import lru_cache
P=1<<44
class A:
 __slots__=('m','x','y','z','e','R')
 def __init__(u,m,x=0,y=0,z=0,e=0):
  u.m=m;u.x=x;u.y=y;u.z=z;u.e=e;u.R=abs(x)+abs(y)+abs(z)+e
 def __add__(u,v):
  return A(u.m+v.m,u.x+v.x,u.y+v.y,u.z+v.z,u.e+v.e)
 def __neg__(u):
  return A(-u.m,-u.x,-u.y,-u.z,u.e)
 def __sub__(u,v):
  return A(u.m-v.m,u.x-v.x,u.y-v.y,u.z-v.z,u.e+v.e)
 def __mul__(u,v):
  e=(abs(u.m)*v.e+abs(v.m)*u.e+u.R*v.R)//P+5
  return A(u.m*v.m//P,(u.m*v.x+v.m*u.x)//P,(u.m*v.y+v.m*u.y)//P,(u.m*v.z+v.m*u.z)//P,e)
 def inv(u):
  if u.m<=u.R:raise Unfit
  d=u.m*u.m
  e=(P*P*u.e)//d+(P*P*u.R*u.R)//(d*(u.m-u.R))+6
  return A(P*P//u.m,-u.x*P*P//d,-u.y*P*P//d,-u.z*P*P//d,e)
 def pos(u):
  l=u.m-u.R;h=u.m+u.R
  if l>=0:return u
  if h<=0:return C(0)
  w=h-l
  return A((2*u.m-l)*h//(2*w),u.x*h//w,u.y*h//w,u.z*h//w,(2*u.e-l)*h//(2*w)+5)
 def lo(u):return u.m-u.R
class Unfit(Exception):pass
@lru_cache(None)
def C(n): # thousandths
 return A(n*P//1000,e=1)
Q=1<<16
def box(a,b,j):
 z=[0,0,0]; z[j]=(b-a)*P//(2000*Q)
 return A((a+b)*P//(2000*Q),*z,2)
def sq(x):return x*x
R=C(170); i=C(2223); m=C(1050); alpha=C(850); beta=C(160)
one=C(1000); zero=C(0); two=C(2000); half=C(500)
def setup(L,p,B,kind):
 r=one+C(250)*B*L
 iE=sq(B*ipress)
 p2=p*p; p3=p2*p; ir=r.inv();ip=p.inv()
 px=p*ir; y=one-px*px*px; z=half*(p*ir*ir-ip)
 g=half*B*ip*ip;cp=half*B*ip;psi=g*y
 w=(C(900)-ir*ir)*p2-R; x=(r-p).pos()
 eta=sq(L)*sq(L)*C(1600).inv()*C(1600).inv()*C(1600).inv()
 h=L-eta
 f=two*iE-B*ip
 aa=C(1320);cc=B*(ip*ip+C(900)-ir*ir)+C(640)*p3*h+C(300)*psi+C(1700)*x*p2
 ee=alpha*(f*z*z+(L*iE-B*(p-one))*x*x)+beta*B*p*h*(L-two*(p-one))-C(21)*L*L
 tau=C(39108)*C(10)*iE+B*ip
 ds=limit(B,kind) # analytic upper bound on D_*
 def at(dd):
  D=one+dd+L-p2
  E=ee+beta*p2*(eta*(f*L-two*B*dd*ip)-C(16000)*D*L*L*L*cinv)
  return D,E
 return B,L,p,ip,p2,p3,g,cp,y,psi,w,aa,cc,tau,at(zero if (one+L-p2).lo()>=0 else p2-one-L),at(ds)

ipress=(C(34098)*C(10)).inv()
cinv=C(1600).inv()*C(1600).inv()*C(1600).inv()
def limit(B,j):
 if j==0:return C(17500)*(C(3159)*C(100)-C(322843)*C(1)*B.inv())
 if j==1:return C(228)
 return (C(11000)+B)*sq(C(34098)*C(10)*B.inv())-one
def bil(M,x,y):
 a,b,c=M
 return (a*x[0]+b*x[1])*y[0]+(b*x[0]+c*x[1])*y[1]
# r1=.45 B p^3 + rr, then s1,d,t,c,f. D endpoints use the SAME choice.
def passes(dat,par):
 B,L,p,ip,p2,p3,g,cp,y,psi,w,aa,cc,tau,lo,hi=dat
 rr,s,d,t,c,f=map(C,par);r=C(450)*B*p3+rr
 u=one-c; l=t*u; v=l*c*p
 H=R+f; ih=H.inv(); iR=R.inv()
 a0=aa-sq(w)*ih
 Z=((R+y)*g-v)*ih
 c0=cc-two*(r+s+t*u*u*p+v+w*(g-Z))
 e0=g*g*(R+two*y)-H*Z*Z-two*g*v-alpha*psi*psi
 tw=(-half*B*y,p*s-i*d*half)
 nw=(cp*(y-one-w*ih),s*w*ih)
 def test(dp):
  D,E=dp
  def matrix(j):
   a=tau-D*cp*cp*j
   b=r+D*cp*s*j
   e=d-D*s*s*j
   if a.lo()<=0:raise Unfit
   fi=(a*e-b*b).inv()
   return (e*fi,-b*fi,a*fi)
  T=matrix(iR);N=matrix(ih) if par[-1] else T
  tx=(tw[0]*g-t*c-D*cp*l*iR,s*(cp+D*l*iR))
  nx=(D*cp*((y-one)*g+Z)-t*c*c*p,r*ip-C(450)*B*p2-D*s*Z)
  A=a0-bil(T,tw,tw)-D*bil(N,nw,nw)
  if A.lo()<=0:raise Unfit
  C1=c0-two*(bil(T,tw,tx)+bil(N,nw,nx))
  E1=E-f*m*m+D*e0-D*D*l*l*iR+two*t*((D+c*c*p2)*i.inv()-c*c-D*cp*u*u)-D*bil(T,tx,tx)-bil(N,nx,nx)
  if E1.lo()<=0:raise Unfit
  G=C(4000)*A*E1-D*C1*C1
  if G.lo()<=0:raise Unfit
  return min(A.lo(),E1.lo(),G.lo())
 try:return min(test(hi),test(lo))
 except Unfit:return 0

# Heuristic only. The chosen row must be proved by passes(); no float enters a sign.
def best(dat):
 B,L,p,ip,p2,p3,g,cp,y,psi,w,aa,cc,tau=(u.m/P for u in dat[:-2]); dp=[(D.m/P,E.m/P) for D,E in dat[-2:]]
 def score(row):
  rr,s,d,t,c,f=row;r=.45*B*p3+rr
  u=1-c;l=t*u;v=l*c*p;H=.17+f
  a0=aa-w*w/H
  Z=((.17+y)*g-v)/H
  c0=cc-2*(r+s+t*u*u*p+v+w*(g-Z))
  e0=g*g*(.17+2*y)-H*Z*Z-2*g*v-.85*psi*psi
  k1=-B*y/2;k2=p*s-2.223*d/2
  k3=cp*(y-1-w/H);k4=s*w/H
  def test(D,E):
   a=tau-D*cp*cp/.17;b=r+D*cp*s/.17;h=d-D*s*s/.17;z=a*h-b*b
   if z<=0 or a<=0:return -1.
   u1=k1*g-t*c-D*cp*l/.17;u2=s*(cp+D*l/.17)
   u3=D*cp*((y-1)*g+Z)-t*c*c*p;u4=rr*ip-D*s*Z
   A=a0-((k1*h-k2*b)*k1+(k2*a-k1*b)*k2)/z
   C1=c0-2*((k1*h-k2*b)*u1+(k2*a-k1*b)*u2)/z
   E1=E-f*1.1025+D*e0-D*D*l*l/.17+2*t*((D+c*c*p2)/2.223-c*c-D*cp*u*u)-D*((u1*h-u2*b)*u1+(u2*a-u1*b)*u2)/z
   a=tau-D*cp*cp/H;b=r+D*cp*s/H;h=d-D*s*s/H;z=a*h-b*b
   A-=D*((k3*h-k4*b)*k3+(k4*a-k3*b)*k4)/z
   C1-=2*((k3*h-k4*b)*u3+(k4*a-k3*b)*u4)/z
   E1-=((u3*h-u4*b)*u3+(u4*a-u3*b)*u4)/z
   return min(A,E1,4*A*E1-D*C1*C1)
  return min(test(*dp[1]),test(*dp[0]))
 return max(range(len(rows)),key=lambda i:score(fr[i]))

rows=[
 [-16,-25,530,40,285,0],
 [0,10,160,0,0,0],
 [-32,-75,80,300,560,130],
 [-20,-40,250,150,720,600],
 [-25,-100,140,360,570,100],
 [-15,-65,120,170,480,0],
 [-10,-65,105,225,520,280],
 [-30,-25,430,80,950,1900],
 [-17,-55,135,115,415,0],
 [-33,-87,102,320,571,50],
 [-27,-96,140,355,570,0],
 [-26,-96,220,340,540,25],
 [-42,-75,280,395,548,145],
 [-60,-65,310,410,550,230],
 [-10,-65,300,220,490,0],
 [-40,-95,155,374,579,80],
 [-36,-83,98,330,588,105],
 [-28,-97,170,363,555,10],
 [-12,-34,440,72,366,0]]
assert all(len(row)==6 and row[2]>=0 and row[3]>=0 and row[5]>=0 for row in rows)
fr=[[i/1000 for i in row] for row in rows]
def run(a,b,p,t,u,v,J,dep=0):
 dl=b-a;ds=t-p;db=v-u
 if max(dl,3*ds,2*db)<=90*Q:
  dat=setup(box(a,b,0),box(p,t,1),box(u,v,2),J)
  if dat[-1][0].m+dat[-1][0].R<0:return (1,dep,P)
  k=best(dat);g=passes(dat,rows[k])
  if g>0:return (1,dep,g)
  if dep>=27:
   for r in rows:
    g=passes(dat,r)
    if g>0:return (1,dep,g)
   assert False,([x/(1000*Q) for x in (a,b,p,t,u,v)],k,J)
 if dl>=max(3*ds,2*db):
  m=(a+b)//2;le=(a,m,p,t,u,v);ri=(m,b,p,t,u,v)
 elif 3*ds>=2*db:
  m=(p+t)//2;le=(a,b,p,m,u,v);ri=(a,b,m,t,u,v)
 else:
  m=(u+v)//2;le=(a,b,p,t,u,m);ri=(a,b,p,t,m,v)
 i,j,x=run(*le,J,dep+1);k,l,y=run(*ri,J,dep+1)
 return i+k,max(j,l),min(x,y)
def replay(cuts=[250,450,650,850,1050,1300,1600]):
 for a,b in zip(cuts,cuts[1:]):
  for j,u,v in [(0,1022,1064),(1,1064,1069),(2,1069,1191)]:
   n,d,mn=run(a*Q,b*Q,900*Q,1180*Q,u*Q,v*Q,j)
   print(a,b,u,n,d,mn,flush=True)

replay()

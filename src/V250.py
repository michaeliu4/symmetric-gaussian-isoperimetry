# V250: a shorter exact certificate for the two endpoints of V246a / V248.
# No imports beyond standard-library combinatorics and caching. Run Python 3 normally, not -O.
from functools import lru_cache
from itertools import product
from math import comb
n=6
P=1<<47
idx=[t for t in product(range(n+1),repeat=3) if sum(t)<=n]
G=len(idx)
def sub(t,s):return tuple(a-b for a,b in zip(t,s))
MUL=[[(i,idx.index(sub(t,s))) for i,s in enumerate(idx) if all(a>=b for a,b in zip(t,s))] for t in idx]
W=[]
for t in product(range(n+1),repeat=3):
 w=[]
 for i,s in enumerate(idx):
  b=1
  for a,k in zip(t,s):
   b*=sum((-1)**(k-j)*comb(a,j)*comb(n-a,k-j) for j in range(k+1))*60//comb(n,k)
  if b:w.append((i,b))
 W.append(w)
class A:
 __slots__='c','e','R'
 def __init__(u,c,e):
  u.c=c;u.e=e;u.R=sum(map(abs,c))+e
 def __add__(u,v):
  return A([a+b for a,b in zip(u.c,v.c)],u.e+v.e)
 def __neg__(u):return A([-i for i in u.c],u.e)
 def __sub__(u,v):
  return A([a-b for a,b in zip(u.c,v.c)],u.e+v.e)
 def __mul__(u,v):
  a,b=u.c,v.c; r=u.R*v.R; out=[]
  for m in MUL:
   t=0
   for i,j in m:
    q=a[i]*b[j];t+=q;r-=abs(q)
   out.append(t//P)
  return A(out,r//P+G+1)
 def inv(u):
  a=u.c[0]; k=u.R-abs(a)
  if a<=k:raise Unfit
  b=[0]*G;b[0]=P*P//a
  for h in range(1,G):
   b[h]=-sum(u.c[i]*b[j] for i,j in MUL[h] if i)//a
  q=A(b,0)
  return A(b,(q*u-one).R*P//(a-k)+1)
 def lo(u):
  c=u.c
  if 2*c[0]>u.R:return 2*c[0]-u.R
  if c[0]<=u.e:return -u.R
  return min(sum(c[i]*b for i,b in w)for w in W)//60**3-u.e
class Unfit(Exception):pass
@lru_cache(None)
def C(n):
 return A([n*P//1000]+[0]*(G-1),1)
Q=1<<16
def box(a,b,j):
 z=[0]*G; z[0]=(a+b)*P//(2000*Q)
 z[idx.index(tuple(int(j==i) for i in range(3)))]=(b-a)*P//(2000*Q)
 return A(z,2)
def sq(x):return x*x
R=C(170); i=C(2223); m=C(1050); alpha=C(850); beta=C(160)
one=C(1000); zero=C(0); two=C(2000); half=C(500)
def setup(L,p,B,kind):
 r=one+C(250)*B*L
 if mode==1:p=r+p*(C(1180)-r)
 if mode==2:p=r+p*(C(900)-r)
 iE=sq(B*ipress)
 p2=p*p; p3=p2*p; ir=r.inv();ip=p.inv()
 px=p*ir; y=one-px*px*px; z=half*(p*ir*ir-ip)
 g=half*B*ip*ip;cp=half*B*ip;psi=g*y
 w=(C(900)-ir*ir)*p2-R; x=zero if mode==1 else r-p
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
 return B,L,p,ip,p2,p3,g,cp,y,psi,w,aa,cc,tau,(zero,at(p2-one-L)[1]),at(ds)

ipress=(C(34098)*C(10)).inv()
cinv=C(1600).inv()*C(1600).inv()*C(1600).inv()
def limit(B,j):
 return C(230)+(B-C(1066))*(C(1900) if j==0 else C(-650))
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
  if D is zero:
   nx=(-t*c*c*p,rr*ip)
   y0=E-f*m*m+two*t*(c*c*p2*i.inv()-c*c)-bil(N,nx,nx)
   return y0.lo()
  tx=(tw[0]*g-t*c-D*cp*l*iR,s*(cp+D*l*iR))
  nx=(D*cp*((y-one)*g+Z)-t*c*c*p,rr*ip-D*s*Z)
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


rows=[
 [-40,-55,320,320,550,20],
 [-30,-80,290,340,540,40],
 [-8,-6,290,45,295,0],
 [-40,-85,100,340,580,95],
 [-28,-74,80,290,580,150],
 [-29,-92,180,310,555,0],
 [-16,-25,530,40,285,0],
 [0,10,160,0,0,0],
 [-32,-75,80,300,560,130],
 [-20,-40,250,150,720,600],
 [-15,-65,120,170,480,0],
 [-10,-65,105,225,520,280],
 [-30,-25,430,80,950,1900],
 [-17,-55,135,115,415,0],
 [-33,-87,102,320,571,50],
 [-42,-75,280,395,548,145],
 [-60,-65,310,410,550,230],
 [-10,-65,300,220,490,0],
 [-40,-95,155,374,579,80],
 [-36,-83,98,330,588,105],
 [-28,-97,170,363,555,10],
 [-12,-34,440,72,366,0]]
codes=[
 "LPLgccPcc",
 "LPLBPgchBcgcPgc",
 "LPPcnPkLbdPLPPvnkPPvrfPLoPote",
 "LPPcnPfBLbtsPPBLPvBnvPvrcBLkfrPBLoPotoe",
 "LLPPlLPiLPdodPetLPPLPouPoBuLusurPPsLusbPPlLPlLtllLPPsLspPLbppPPLPlspppLPPjjjPjj",
 "LLPPlBLPidPetdPBLPBLPouPoBLususussBLrbaPPllPBLPsBLsppPBLPlsppppBLPBLbpppqqLPPjjjPPjmm"]
def certify(domain,it):
 a=next(it)
 if a in 'LPB':
  j='LPB'.index(a);lo,hi=domain[j]; mid=(lo+hi)//2
  def subinterval(v):
   return certify(domain[:j]+[v]+domain[j+1:],it)
  n1,g1=subinterval((lo,mid));n2,g2=subinterval((mid,hi))
  return n1+n2,min(g1,g2)
 j=ord(a)-ord('a'); assert 0<=j<len(rows)
 par=rows[j];assert par[2]>0 and par[3]>=0 and par[5]>=0
 dat=setup(*[box(lo,hi,h) for h,(lo,hi) in enumerate(domain)],side)
 g=passes(dat,par)
 assert g>0,(domain,j)
 return 1,g

for mode in (1,2,3):
 for side in (0,1):
  it=iter(codes[(mode-1)*2+side])
  b=(1022,1066,1191)
  intervals=[(250,710),(0,1000)] if mode<3 else [(710,1600),(900,1180)]
  intervals+=[(b[side],b[side+1])]
  cnt,val=certify([(a*Q,b*Q) for a,b in intervals],it)
  assert next(it,None) is None
  print(mode,side,cnt,val)

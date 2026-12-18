# Optional S-OPTION-03. Uniform two-column completion on all p>=1.18, L=.25--1.60.
# Python 3 with SymPy. All coefficients rational. Run with assertions enabled.
from sympy import QQ as F
from sympy.polys.rings import ring
from math import comb,lcm
from functools import lru_cache
RR,L,p,B=ring('L,p,B',F)
def c(x): return F(x,1000)
inv=c(2223);m=c(1050);R=c(170);k=c(1375);sig=c(900);al=c(850)
def chart(t):
 u=p-c(1180); v=L-c(700); z=B-c(1065)
 if t==0:
  return c(765)+c(113)*u+c(74)*v+c(473)*z,-c(6)+c(8)*u+c(71)*v,c(453)+c(63)*u-c(93)*v,RR.zero,c(0),RR.zero
 if t==1:
  return c(824)-c(193)*u+c(545)*z,c(27)+c(183)*u-c(102)*v,c(415)-c(125)*v,c(916)*(L-c(650))**2+c(288)*u,-c(219),c(1013)*(L-c(750))
 return c(1430)-c(720)*L,RR(c(180)),RR(c(550)),c(1750)*(L-c(500))**2,-c(420),RR.zero
def signs(t,useX):
 a,s,d,f,h,df=chart(t)
 II=(B*F(50000,17049))**2;taup=F(39108,100000)*II*p+B
 r=1+B*L/4;q=p**2*r**3;D=1+c(228)+L-p**2
 x=(r-p if useX else RR.zero)
 pi=d*p,-p*a,taup; J=taup*d-p*a*a
 def mult(v,M,u):
  x,y=v;X,Y=u;b,c,d=M
  return b*x*X+c*(x*Y+y*X)+d*y*Y
 b=B/2; v=b,-s*p
 U=mult(v,pi,v)
 def Q(l):return l*p*p*J-D*U
 def P(l):
  A,C,E=pi;X,Y=v
  return p*l*A-D*Y*Y,p*l*C+D*X*Y,p*l*E-D*X*X
 H=R+f; dn=Q(H);dt=Q(R);pn=P(H);pt=P(R)
 Y=r**3-p**3;w=(sig*r*r-1)*p**4*r
 psi=b*Y;wf=w+q*f;Z=psi-b*r**3*f-h*f*p*r**3
 # tw,tx,n scaled q, a0,an scaled pq
 tw=-b*Y*p*p,q*(p*s-inv*d/2)
 tx=-b*b*Y,p*s*b*r**3
 n=b*p*Y,-s*q
 a0=h*f*q,(a-c(450)*B*p**3)*q
 an=a0[0]+D*b*b*Y,a0[1]-D*s*b*p*r**3
 nt=mult(n,pi,v); kt=mult(an,pi,v)
 na=p*p*(D*mult(n,pn,n)-2*D*wf*nt+p*wf**2*J)
 nc=2*p*(mult(n,pn,an)-wf*kt+p*D*Z*nt-p*p*wf*Z*J)
 ne=mult(an,pn,an)+2*D*p*Z*kt+D*p*p*p*Z**2*J
 ta=p*p*mult(tw,pt,tw)
 tc=2*p*p*mult(tw,pt,tx)
 te=p*p*mult(tx,pt,tx)
 H0=(L*c(625))**3;eta=L*H0;z=(p*p-r*r)/2
 Ab=q*q*(c(1150)+f)+2*w*q
 Cb=q*(B*r**3+B*(sig*r*r-1)*p*p*r-2*al*psi+B*f*r**3+2*f*h*p*r**3+q*(c(640)*p**3*(L-eta)+2*al*x*p**2-2*s-2*a-df))
 def base(D0):
  dd=D0+p*p-1-L
  return al*((2*p*II-B)*p*r*r*z*z-psi**2*D0+(II*L-B*(p-1))*q*q*x*x)+q*q*(-c(21)*L**2+c(160)*B*p*(L-eta)*(L-2*(p-1))+c(160)*p*(eta*((2*II*p-B)*L-2*B*dd)-16*D0*H0*p)-f*m*m-f*h*h-2*h*f*k)+r**6*(f*D0*b*b+2*h*f*p*(b*D0+p)-df*D0*b*p*p)
 E0=base(RR.zero)*p*p*J-mult(a0,pi,a0)
 if t:
  A=p*Ab*dn*dt-na*dt-ta*dn
  C=p*Cb*dn*dt-nc*dt-tc*dn
  E=p*base(D)*dn*dt-ne*dt-D*te*dn
 else:
  A=p*Ab*dt-na-ta
  C=p*Cb*dt-nc-tc
  E=p*base(D)*dt-ne-D*te
 return dt,E0,A,C,E
def integer(u,den=None):
 if den is None:den=lcm(*(int(x.denominator) for x in u.values()))
 return den,{i:int(den*x) for i,x in u.items()}
def det(A,C,E):
 scale=lcm(*(int(v.denominator) for f in (A,C,E) for v in f.values()))
 assert all(max(f.degrees())<120 for f in (A,C,E))
 # Pack three exponents in base 256. Product after D times square has exponents <=240.
 def encode(f):
  return [(i+256*j+65536*k,x) for (i,j,k),x in integer(f,scale)[1].items()]
 def times(x,y):
  g={}
  for i,a in x:
   for j,b in y:
    g[i+j]=g.get(i+j,0)+a*b
  return g
 u=encode(C)
 h=times(encode(A),encode(E))
 g=times(u,u)
 y={k:4000*x for k,x in h.items()}
 for k,x in g.items():
  y[k]=y.get(k,0)-1228*x
  y[k+1]=y.get(k+1,0)-1000*x
  y[k+512]=y.get(k+512,0)+1000*x
 return scale**2*1000,{(i%256,(i//256)%256,i//65536):t for i,t in y.items() if t}
def project(f,top):
 # Substitute L=(p^2-1.228)(1-z)+z*top/1000
 den,H=f
 a={}
 for (i,j,k),v in H.items():a.setdefault(i,{})[(0,j,k)]=v
 out={};v=1
 for i in range(max(a),-1,-1):
  b={k:v*t for k,t in a.get(i,{}).items()}
  for (h,j,k),x in out.items():
   for w,n,m in [(1000,0,2),(-1228,0,0),(-1000,1,2),(1228+top,1,0)]:
    z=(h+n,j+m,k)
    b[z]=b.get(z,0)+w*x
  out={k:t for k,t in b.items() if t}
  v*=1000
 return den*(v//1000),out
@lru_cache(None)
def tr(n,a,b):
 return [[sum(comb(j,l)*comb(n-j,k-l)*a**(j-l)*b**l for l in range(max(0,k+j-n),min(k,j)+1))*1000**(n-j) for k in range(n+1)] for j in range(n+1)]
def verify(f,box):
 # Table c is the integer numerator of one polynomial in monomial basis.
 den,c=f
 deg=tuple(map(max,zip(*c)))
 for n,ab in zip(deg,box):
  M=tr(n,*ab)
  a={}
  for (i,j,k),v in c.items():
   V=a.setdefault((j,k),[0]*(n+1))
   for h,l in enumerate(M[i]):V[h]+=v*l
  c={(j,k,i):w for (j,k),V in a.items() for i,w in enumerate(V)}
 # Return the floor of the smallest actual Bernstein control in 10^(-9) units.
 u,v,w=deg
 assert len(c)==(u+1)*(v+1)*(w+1)
 mn=min((10**9*z)//(den*1000**sum(deg)*comb(u,i)*comb(v,j)*comb(w,k)) for (i,j,k),z in c.items())
 assert mn>0
 return deg,len(c),mn



count=0
mins=[10**100]*4
for t in range(3):
 for xx in [False,True]:
  dt,E0,A,C,E=signs(t,xx)
  for no,f in enumerate((integer(dt),integer(E0),integer(A),det(A,C,E))):
   if t==0:
    tests=[(f,((250,750),(1180,1215),(1022,1191))),
           (project(f,750),((0,1000),(1215,1300),(1022,1191)))]
   if t==1:
    cuts=[(750,1600)] if no!=3 else [(750,950),(950,1200),(1200,1600)]
    tests=[(f,(v,(1180,1300),(1022,1191))) for v in cuts]
   if t==2:
    cuts=[(0,1000)] if no!=3 or xx else [(0,500),(500,1000)]
    g=project(f,1600)
    tests=[(g,(v,(1300,1682),(1022,1191))) for v in cuts]
   for g,edges in tests:
    deg,n,z=verify(g,edges)
    count+=n;mins[no]=min(mins[no],z)
    print(t,int(xx),no,edges,deg,n,z,flush=True)
print(count,mins)

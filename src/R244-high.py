
# R244-high: SymPy exact graph certificate (assertions required)
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
R,L,p,B=ring('L,p,B',QQ)
def C(x):return QQ(x,1000)
R0=C(170); i=C(2340);m=C(1044);alpha=C(850)
r=1+C(250)*B*L;x=r-p;U=r**3-p**3

def pol(zone,hi):
 cap=C(195)-(C(1800) if hi else C(-3500))*(B-C(1054))
 D=1+cap+L-p**2
 if zone==0:
  r1=C(450)*B*p**3+C(250)*x
  d=C(200)*p**2; f=C(4500)*x**2
 elif zone==1:
  r1=C(850)-C(250)*L
  d=C(420); f=R.zero
 else:
  r1=C(1300)-C(700)*L
  d=C(370); f=C(80)+C(1600)*(L-C(800))
 H=R0+f; off=r1-C(450)*B*p**3
 ie=(B*QQ(100000,30731))**2
 F=2*p*ie-B
 tau2=QQ(4027,10000)*p**2*ie+B*p
 a=tau2*d-p*p*r1*r1
 JN=H*a-D*d*B**2/4; JT=R0*a-D*d*B**2/4
 q=p**2*r**3;gy=B*U/2
 qw=-gy*p**2+i*r1*q/2;qx=-B*gy/2
 nw=(C(900)*r**2-1)*r*p**4-R0*q;nx=-(R0*r**3+U)*B/2
 bw=-p**5;bx=-B*p**3/2
 def nterm(n,b,N,c):return -a*n*N+D*B**2*d*(n*c+N*b)/4-D*H*B**2*d*b*c/4
 N0=nterm(nw,bw,nw,bw)
 N1=2*nterm(nw,bw,nx,bx)+B*r1*off*(H*bw-nw)*q
 N2=D*(nterm(nx,bx,nx,bx)+B*r1*off*(H*bx-nx)*q)-off**2*(H*tau2-D*B**2/4)*p**2*r**6
 hp=QQ(8,27)*L**3
 eta=L*hp; h=L-eta
 A0=(C(1320)-i*i*d/4)*q**2
 C0= ((1+R0)*B*r**3+C(300)*gy+q*(C(640)*p**3*h-2*r1))*q
 Eb=alpha*(F*p*r**2*(p**2-r**2)**2/4 )+ (C(160)*B*p*h*(L-2*(p-1))-C(18)*L**2-f*m**2)*q*q
 def signed(dd):return Eb+C(160)*p*q**2*(eta*(F*L-2*B*dd)-16*p*(1+dd+L-p**2)*hp)
 E0=signed(p**2-1-L)*a-off**2*tau2*p**2*r**6
 Etop=signed(cap)+D*(B**2*((R0*r**6+2*U*r**3)-alpha*U**2)/4)
 Q0=JT*JN
 tcor=p*p*d*R0*JN
 A=A0*Q0-tcor*qw**2+N0*JT


 def div(P,Q):
  out,rem=divmod(P,Q)
  assert not rem
  return out
 G0=4*A0*Etop-D*C0**2
 G1=4*(A0*N2+Etop*N0)-2*D*C0*N1
 G2=div(4*N0*N2-D*N1**2,JN)
 G=JT*(G0*JN+G1+G2)-4*p*p*d*R0*((A0*JN+N0)*D*qx**2+(Etop*JN+N2)*qw**2-D*(C0*JN+N1)*qw*qx)
 return [JT,div(E0,p*r**2),A,G]
from math import lcm,comb
from math import prod
from functools import lru_cache
@lru_cache(None)
def factors(a,b,d):
 M=[[comb(u,j)*a**(u-j)*b**j for j in range(u+1)] for u in range(d+1)]
 return [[1000**(d-u)*sum(M[u][k]*comb(d-u,j-k) for k in range(max(0,u+j-d),min(u,j)+1)) for u in range(d+1)]for j in range(d+1)]
def bchk(T,edges):
 scale=lcm(*(t.denominator for t in T.values()))
 pol={k:int(v*scale)for k,v in T.items()}
 for j,((a,b),d) in enumerate(zip(edges,T.degrees())):
  ff=factors(a,b,d)
  lines={}
  for key,v in pol.items():
   lines.setdefault(key[1:],[]).append((key[0],v))
  pol={k+(i,):sum(f[u]*t for u,t in ts) for k,ts in lines.items() for i,f in enumerate(ff)}
  scale*=1000**d
 ds=T.degrees()
 assert len(pol)==prod(d+1 for d in ds)
 assert min(pol.values())>0
 
 # 10^8 times the least normalized Bernstein coefficient, rounded down
 return min(v*10**8//(scale*prod(comb(d,j) for j,d in zip(key,ds))) for key,v in pol.items())

def subst(T,R0):
 R0=R.from_dict({(u,a,b):v for (a,u,b),v in R0.items()})
 T=R.from_dict({(u,a,b):v for (a,u,b),v in T.items()})
 m=max(k[0] for k in T)
 t=R.zero
 for l in range(m,-1,-1):
  s=R.from_dict({(0,u,b):v for (a,u,b),v in T.items() if a==l})
  t=t*R0+s
 return R.from_dict({(u,a,b):v for (a,u,b),v in t.items()})


for zone in [0,1,2]:
 for hi in [0,1]:
  V=pol(zone,hi)
  cap=C(195)-(C(1800) if hi else C(-3500))*(B-C(1054))
  if zone:
   t=C(1500 if zone==2 else 1300)
   mapp=C(1150)+p*((t*t+1+cap+L)/(2*t)-C(1150))
   V=[subst(v,mapp) for v in V]
  for a,b,l,h in [[(450,800,900,1150),(800,1500,900,1150)],[(250,800,0,1000)],[(800,1500,0,1000)]][zone]:
   edges=[(a,b),(l,h),(1054,1160) if hi else (1018,1054)]
   print(edges,[bchk(P,edges) for P in V],flush=True)

# R243-low, adapting V251: exact QQ signs; Python 3 + SymPy, run normally (assertions on).

from sympy.polys.rings import ring
from sympy.polys.domains import QQ
R,L,p,B=ring('L,p,B',QQ)
def C(x):return QQ(x,1000)
R0=C(170); i=C(2340);m=C(1044);alpha=C(850);kappa=C(1300); j=C(80)
r=1+C(250)*B*L;x=r-p;U=r**3-p**3
def pol(pos,hi):
 d=(C(250) if pos else C(100))*p**4;r1=C(450)*B*p**3
 cap=C(195)-(C(1800)*(B-C(1054)) if hi else 0)
 D=1+cap+L-p**2
 ie=(B*QQ(100000,30731))**2
 F=2*p*ie-B
 a=QQ(4027,10000)*p*ie+B-(C(810) if pos else C(2025))*B**2*p**3
 H=R0*p+4*x**2; z=j*(1-C(900)*p**2); J=R0*p**2+z*D
 DN=H*a-D*B**2/4; DT=J*a-D*B**2*p/4
 q=p**2*r**3;gy=B*U/2; Y0=B/2-kappa*p
 qt=-B*U*p**2/2+i*r1*q/2;jt=-B*gy/2
 Tw=p**2;Tx=Y0
 nw=(C(900)*r**2-1)*r*p**4-R0*q;nx=-(R0*r**3+U)*B/2
 bw=-p**5;bx=-B*p**3/2
 def nterm(n,b,N,c):return -a*p**2*n*N+D*B**2*p*(n*c+N*b)/4-D*H*B**2*b*c/4
 def tterm(t,h,T,g):return z*(R0*a*p-D*B**2/4)*t*T*r**6-D*z*B*(h*T+g*t)*r**3/2-J*h*g
 T0=tterm(Tw,qt,Tw,qt)
 T1=2*tterm(Tw,qt,Tx,jt)
 T2=tterm(Tx,jt,Tx,jt)
 N0=nterm(nw,bw,nw,bw)
 N1=2*nterm(nw,bw,nx,bx)
 N2=nterm(nx,bx,nx,bx)
 hp=QQ(8,27)*L**3 if pos else 0
 eta=L*hp; h=L-eta
 Ab=(C(1320)-i*i*d/4)*q**2
 Cb= ((1+R0)*B*r**3+C(300)*gy+q*(C(640)*p**3*h-2*r1))*q
 # e base multiplied by q²
 Eb=alpha*(F*p*r**2*(p**2-r**2)**2/4 )+ (C(160)*B*p*h*(L-2*(p-1))-C(18)*L**2)*q*q
 Eb-=4*x*x*p**3*r**6*m**2
 def signed(dd):return Eb+C(160)*p*q**2*(eta*(F*L-2*B*dd)-16*p*(1+dd+L-p**2)*hp)
 E0=signed(p**2-1-L)
 Etop=signed(cap)+D*(B**2*((R0*r**6+2*U*r**3)-alpha*U**2)/4-z*m*m*p**2*r**6)
 Q0=p*DT*DN
 A=Ab*Q0+T0*p*p*DN+N0*DT
 C1=Cb*Q0+T1*p*p*DN+N1*DT
 E1=Etop*Q0+D*(T2*p*p*DN+N2*DT)
 G=4*A*E1-D*C1**2
 def div(P,Q):
  out,rem=divmod(P,Q)
  assert not rem
  return out
 return [div(DN,B),div(DT,B),div(E0,p*r**2),div(A,p**5*B**2),div(G,DN*DT*p**7*B**2)]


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
 m=max(k[0] for k in T)
 t=R.zero
 for l in range(m,-1,-1):
  s=R.from_dict({(0,u,b):v for (a,u,b),v in T.items() if a==l})
  t=t*R0+s
 return t

for hi in (False,True):
 z=pol(False,hi)
 cap=C(195)-(C(1800)*(B-C(1054)) if hi else 0)
 for ib,(ll,uu) in enumerate([(350,820),(820,920),(920,960)]):
  lmax=0 if ib<2 else -C(280)
  ref=(p*p-1-cap)*(1-L)+lmax*L
  edges=[(0,1000),(ll,uu),((1054,1160 if ib<2 else 1093) if hi else (1018,1054))]
  print(edges,[bchk(subst(P,ref),edges) for j,P in enumerate(z) if j!=2],flush=True)
z=pol(True,False)
for l,h,u in [(0,250,920),(0,1500,900),(250,450,1015)]:
 edges=[(l,h),(350,u),(1018,1160)]
 print(edges,[bchk(P,edges) for P in z],flush=True)
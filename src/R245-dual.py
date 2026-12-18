
# R245-dual: SymPy exact graph certificate (assertions required)
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
R,L,p,B=ring('L,p,B',QQ)
def C(x):return QQ(x,1000)
R0=C(170); i=C(2223);m=C(1050);alpha=C(850)
r=1+C(250)*B*L;x=r-p;U=r**3-p**3


def roof(hi):
 return C(230)-(C(1800) if hi else C(-900))*(B-C(1068))
def pol(row,hi):
 l,h,tc,t1,t2,j1,d1,f1,f2,charge=row
 cap=roof(hi); D=1+cap+L-p**2
 s=C(j1);d=C(d1);r1=C(t1)+C(t2)*(L-C(l));f=C(f1)+C(f2)*(L-C(l))
 H=R0+f;off=r1-C(450)*B*p**3
 ie=(B*QQ(100000,34098))**2
 F=2*p*ie-B;tau2=QQ(39108,100000)*p**2*ie+B*p
 a=tau2*d-p*p*r1*r1
 phi=d*B**2/4+B*s*p*r1+tau2*s**2
 JN=H*a-D*phi;JT=R0*a-D*phi
 q=p**2*r**3; gy=B*U/2
 uw=-gy*p**2;ux=-B*gy/2
 vw=(p*s-i*d/2)*q;vx=p*s*B*r**3/2
 nw=(C(900)*r**2-1)*r*p**4-R0*q;nx=-(R0*r**3+U)*B/2
 bw=-p**5;bx=-B*p**3/2
 def tterm(u,v,U,V):
  return -R0*(p**2*d*u*U-p**2*r1*(u*V+v*U)+tau2*v*V)+D*(p*s*u+B*v/2)*(p*s*U+B*V/2)
 def nterm(n,b,N,c):
  return -a*n*N+D*(d*B**2/4+B*p*s*r1/2)*(n*c+N*b)-D*(H*d-D*s**2)*B**2*b*c/4
 def lin(n,b):
  return off*(B*(p*H*r1+D*s*B/2)*b-(B*r1*p+2*s*tau2)*n)*p*r**3
 N0=nterm(nw,bw,nw,bw)
 N1=2*nterm(nw,bw,nx,bx)+lin(nw,bw)
 N2=D*(nterm(nx,bx,nx,bx)+lin(nx,bx))-off**2*(H*tau2-D*B**2/4)*p**2*r**6
 T0=tterm(uw,vw,uw,vw)
 T1=2*tterm(uw,vw,ux,vx)
 T2=D*tterm(ux,vx,ux,vx)
 hp=QQ(125,512)*L**3; eta=L*hp; hh=L-eta
 A0=C(1320)*q**2
 C0= ((1+R0)*B*r**3+C(300)*gy+q*(C(640)*p**3*hh-2*(r1+s)))*q
 Eb=alpha*F*p*r**2*(p**2-r**2)**2/4+(C(160)*B*p*hh*(L-2*(p-1))-C(21)*L**2-f*m**2)*q*q
 def signed(dd):return Eb+C(160)*p*q**2*(eta*(F*L-2*B*dd)-16*p*(1+dd+L-p**2)*hp)
 E0=signed(p**2-1-L)*a-off**2*tau2*p**2*r**6
 Etop=signed(cap)+D*(B**2*((R0*r**6+2*U*r**3)-alpha*U**2)/4-QQ(charge,10000)*q**2)
 A=A0*JT*JN+T0*JN+N0*JT
 def div(P,Q):
  out,rem=divmod(P,Q)
  assert not rem
  return out
 G0=4*A0*Etop-D*C0**2
 def linm(A,C,E,B,H,F):return 4*(A*F+B*E)-2*D*C*H
 def diag(A,C,E,J):return div(4*A*E-D*C**2,J)
 Gn=linm(A0,C0,Etop,N0,N1,N2)+diag(N0,N1,N2,JN)
 Gt=linm(A0,C0,Etop,T0,T1,T2)+diag(T0,T1,T2,JT)
 G=JT*JN*G0+JT*Gn+JN*Gt+linm(N0,N1,N2,T0,T1,T2)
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


rows=[
 (250,600,1240,760,40,20,480,0,0,0),
 (600,800,1400,780,-50,30,440,0,0,205),
 (800,1150,1450,840,-350,47,405,0,1050,220),
 (1150,1600,1600,670,-1300,48,330,430,2100,230)]
for row in rows:
 for hi in [0,1]:
  V=pol(row,hi)
  t=C(row[2])
  mapp=C(1180)+p*((t*t+1+roof(hi)+L)/(2*t)-C(1180))
  V=[subst(v,mapp) for v in V]
  edges=[row[:2],(0,1000),(1068,1191) if hi else (1022,1068)]
  print(edges,[bchk(P,edges) for P in V],flush=True)

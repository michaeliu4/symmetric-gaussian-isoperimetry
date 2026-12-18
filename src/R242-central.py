# R242-central (V252 adaptation): 4 fixed polynomial signs in each of 8 charts. Python 3 + SymPy, assertions on.

from sympy.polys.rings import ring
from sympy.polys.domains import QQ
RR,L,p,B=ring('L,p,B',QQ)
def C(x):return QQ(x,1000)
R=C(170); i=C(2340);alpha=C(850)
r=1+C(250)*B*L;Y=r**3-p**3
d=C(150)*p**4;r1=C(450)*B*p**3
D=1+C(195)+L-p**2
ie=(B*QQ(100000,30731))**2
F=2*p*ie-B
u=R*(QQ(40187,100000)*p**2*ie+B*p-C(1350)*B**2*p**4)-D*B**2/4
M=p**4*r**6; W=(C(900)*r**2-1)*p**2*r
tw=p**3*(i*r1*r**3-B*Y)/2;tx=-p*B**2*Y/4
nw=B*p**2*(Y-W/R)/2;nx=B**2*Y*(1+1/R)/4
A=u*((C(1150)-i*i*d/4)*M+p**4*W*(2*r**3-W/R))-R*(tw**2+D*nw**2)
def core(pos):
 x=0
 hp=QQ(8,27)*L**3 if pos else 0
 eta=L*hp; h=L-eta
 # C times M
 C0=B*(r**3+(C(900)*r*r-1)*r*p*p)*p**2*r**3 + M*(C(640)*p**3*h+C(1700)*x*p**2-2*r1)+B*Y*p**2*(W/R-alpha*r**3)
 C1=u*C0-2*R*(tw*tx+D*nw*nx)
 Eb=alpha*(F*p*r**2*(p**2-r**2)**2/4 + M*(L*ie-B*(p-1))*x**2)+ (C(160)*B*p*h*(L-2*(p-1))-C(18)*L**2)*M
 def signed(dd):return Eb+C(160)*p*M*(eta*(F*L-2*B*dd)-16*p*(1+dd+L-p**2)*hp)
 E0=signed(p**2-1-L)
 Etop=signed(C(195))-D*B**2*Y**2*(alpha+1/R)/4
 E1=Etop*u-R*D*(tx**2+D*nx**2)
 G=4*A*E1-D*C1**2
 def div(P,Q):
  out,rem=divmod(P,Q)
  assert not rem
  return out
 return [div(u,B),div(E0,p*r**2),div(A,p**4*B),div(G,p**4*B**2)]

from math import lcm,comb
from math import prod
from functools import lru_cache
@lru_cache(None)
def factors(a,b,d):
 M=[[comb(u,j)*a**(u-j)*b**j for j in range(u+1)] for u in range(d+1)]
 return [[1000**(d-u)*sum(M[u][k]*comb(d-u,j-k) for k in range(max(0,u+j-d),min(u,j)+1)) for u in range(d+1)]for j in range(d+1)]
def bchk(T,edges,strict):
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
 assert min(pol.values())>=0
 if strict:
  assert len(pol)==prod(d+1 for d in ds) and min(pol.values())>0
 # floor of least positive Bernstein coefficient x 10^10
 qty=min(v*10**10//(scale*prod(comb(d,j) for d,j in zip(ds,key))) for key,v in pol.items() if v)
 return qty
def project(P,ref):
 # compose p->ref by Horner
 m=max(k[1] for k in P)
 t=RR.zero
 for l in range(m,-1,-1):
  s=RR.from_dict({(a,0,b):v for (a,u,b),v in P.items() if u==l})
  t=t*ref+s
 return t


charts=[
 (0,-280,[r+p*(C(253)+C(167)*L-C(150)*B),r+p*L*C(200),r+C(200)*L-C(80)*p]),
 (0,250,[r+p*L*C(200),r+C(200)*L+C(109)*p,r-p*(C(80)+C(290)*L)]),
 (250,450,[r+p*(C(1150)-r),r+p*(C(1015)-r)])]
for lo,hi,refs in charts:
 z=core(hi>0)
 edges=[(lo,hi),(0,1000),(1018,1160)]
 for ref in refs:
  print(lo,hi,ref,[bchk(project(h,ref),edges,j in (0,2)) for j,h in enumerate(z)])
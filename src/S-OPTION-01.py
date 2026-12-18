# S-OPTION-01. Optional alternative to V247 section 2 only.
# Python 3 + SymPy, no variable-depth subdivision and no floating arithmetic.
from sympy import QQ as F
from sympy.polys.rings import ring
from math import comb,lcm
from functools import lru_cache
Q,L,p,B=ring('L,p,B',F)
q=lambda x:F(x,1000)
R=q(110); d=q(91); i=q(2223); k=q(1375);K=q(2381);m=q(1050)
sig=q(900); alpha=q(850);bet=q(160)
def pol(low,neg):
 r=1+B*L/4
 x=r-p;y=r**3-p**3
 z=(p*p-r*r)/2 # pr^2
 psi=B*y/2 # p^2 r^3
 e=B*B/q(341)**2
 s=(q(1400)*B/2-R*p*p) if low else q(5800)*B*x*x/2 # p^2
 v=R*r*r-(sig*r*r-1)*p*p # r^2
 Z=psi*p*p-s*(B/2)*r**3 # p^4 r^3
 S=R*p*p+s # p^2 times S
 delta=d*y*y # p^2 r^6
 t=0 if low else delta
 eta=0 if neg else L**4/q(1600)**3
 ep=0 if neg else 4*L**3/q(1600)**3
 A=2-alpha+R-d*sig**2*i**2*p**6
 C=(B*(1-sig*p**5+sig*p*p)+4*bet*p**5*(L-eta)+2*alpha*x*p**4)*r**6 -B*p*p*r**4+ (q(300)*psi+2*d*sig*p**4*y)*r**3-2*p*k*t
 D=1+L-p*p+q(228)
 base=alpha*((2*e*p-B)*z*z*p**3*r**8+(e*L-B*(p-1))*x*x*p**6*r**12)
 base+=(-q(21)*L**2 +bet*B*p*(L-eta)*(L-2*(p-1))+bet*p*eta*((2*e*p-B)*L-2*B*q(228)))*p**6*r**12
 base-=s*m*m*p**4*r**12
 E=base+D*((s*B*B/4-4*bet*p**8*ep)*r**12-alpha*psi*psi*p*p*r**6+t*((k*k-m*m)*p-k*B)*p**3*r**6-(delta-t)*K*K*p**4*r**6)-D*D*k*k*t*t*p*p/R
 G=S*A*r**4-p*p*v*v
 H=4*G*E-D*(S*C*C*p*p*r**4-4*C*v*Z*p*p*r**5+4*A*Z*Z*r**10)
 return [G,base,H]
@lru_cache(None)
def tr(n,a,b):
 return [[sum(comb(j,l)*comb(n-j,k-l)*a**(j-l)*b**l for l in range(max(0,k+j-n),min(k,j)+1))*1000**(n-j) for k in range(n+1)] for j in range(n+1)]
def verify(f,box):
 # Table c is the integer numerator of one polynomial in monomial basis.
 den=1
 for v in f.values():den=lcm(den,int(v.denominator))
 deg=tuple(f.degrees())
 c={i:int(v*den) for i,v in f.items()}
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
def run():
 total=0
 for lo,hi,p0,p1 in [(-160,0,347,600),(0,1600,347,600),(-160,0,600,950),(0,1600,600,900),(0,250,900,950)]:
  box=((lo,hi),(p0,p1),(1022,1191))
  results=[verify(f,box) for f in pol(p1<=600,hi<=0)]
  total+=sum(n for _,n,_ in results)
  print(box,results)
 print('total controls',total)
run()

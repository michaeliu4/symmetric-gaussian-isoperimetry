# Optional S-OPTION-02: exact tests for the entire S99ya negative strip.
# Python 3 + SymPy, run with assertions. All witness formulas are global.
from sympy import QQ as F
from sympy.polys.rings import ring
from math import comb,lcm
from functools import lru_cache
Q,L,p,B=ring('L,p,B',F)
q=lambda x:F(x,1000)
i=q(2223); k=q(1375);m=q(1050);d=q(82)
sig=q(900); alpha=q(850);bet=q(160)
def cap(hi):
 return q(228) - (q(650)*(B-q(1069)) if hi else 0)
def pol(hi,low):
 r=1+B*L/4
 x=(r-p if low else Q.zero)
 y=r**3-p**3
 z=(p*p-r*r)/2 # pr^2
 psi=B*y/2 # p^2 r^3
 e=B*B/q(341)**2
 s=q(2500)*(r-p)**2 # p^2
 v=-2*L**3
 mm=-q(35)*L
 mu=mm*p**4
 D=1+L-p*p+cap(hi)
 h=1+3*D
 R=q(170)+q(108)*D # h
 S=R*p**2+s*h # hp^2
 U=R+D*v*h # h
 a=R*r**2-(sig*r*r-1)*p*p*h # hr^2
 b=v*p+i*mu
 c=psi*p*p-s*(B/2)*r**3 # p^4 r^3
 delta=d*y*y+mm*mm*p**4*r**6/(d*sig**2) # p^2 r^6
 t=v*p**2*r**6+delta
 j=k*t-v*p*B*r**6/2 # p^2r^6
 a0=2-alpha-d*sig**2*i**2*p**6+p*b+i*mu*p # A0-R
 A=R+h*a0 # h
 C=(B*(1-sig*p**5+sig*p*p)+4*bet*p**5*L+2*alpha*x*p**4+mm*p**5*(i*B-2*p))*r**6-B*p*p*r**4+(q(300)*psi+2*d*sig*p**4*y)*r**3-2*p*j # p²r^6
 E0=alpha*((2*e*p-B)*z*z+(e*L-B*(p-1))*x*x*p**3*r**4)
 E0+=(-q(21)*L**2+bet*B*p*L*(L-2*(p-1)))*p**3*r**4
 E0-=s*m*m*p*r**4 # p³r^4
 E=E0*p**3*r**2+D*(s*B*B*r**6/4-alpha*psi*psi*p*p+t*((k*p-B/2)**2-(m*p)**2)*p**2-delta*B**2*p**2/4) # p^6r^6
 w=(sig*r*r-1)*p*p
 Y=(R*(s+a0*p**2)+h*s*a0)*r**4+2*R*w*p*p*r*r-p*p*w*w*h # hp²r⁴(S A−a²)
 G=U*Y-D*S*b*b*h*r**4 # h²p²r^4
 H=4*G*E*r**6-D*(S*U*C*C*p*p*r**4+4*U*(A*c*c*r**10-C*a*c*p*p*r**5)+4*S*D*(A*j*j+C*b*j*h)*p*p*r**4-4*D*(a*j*p*p+b*c*h*r**5)**2)
 return [E0,G,H]
def project(P,hi):
 # compose L -> p²−1−cap+z*(1+cap-p²−.16)
 hz=p*p-1-cap(hi)
 v=hz-L*(hz+q(160))
 t=Q.zero
 for i in range(P.degrees()[0],-1,-1):
  t=v*t+Q.from_dict({(0,j,k):c for (u,j,k),c in P.items() if u==i})
 return t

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


for hi in [False,True]:
 for low in [True,False]:
  print('building',hi,low,flush=True)
  for j,f in enumerate(pol(hi,low)):
   print(j,f.degrees(),len(f),flush=True)
   t=project(f,hi)
   for left,right in [(347,815),(815,880),(880,921),(921,960),(960,1040)]:
    if not low and right<=815:continue
    box=((0,1000),(left,right),((1069,1191) if hi else (1022,1069)))
    print(left,verify(t,box),flush=True)

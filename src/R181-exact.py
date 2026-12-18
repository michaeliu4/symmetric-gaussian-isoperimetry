# R181 optional rational binomial checks with Sympy; no integral evaluation.

from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import comb
from fractions import Fraction
from functools import lru_cache
R,b,x,z=ring('b,x,z',QQ)
def n(v): return QQ.convert(Fraction(str(v)))
@lru_cache(None)
def wt(i,j,D,l,r):
 if r==None:return comb(i,j)*l**(i-j) if j<=i else 0
 return sum(comb(i,k)*l**(i-k)*(r-l)**k*QQ(comb(j,k),comb(D,k)) for k in range(min(i,j)+1))
def mini(F,m,ran):
 L=dict(F)
 for axis in reversed(range(3)):
  l,r=ran[axis]; y=m[axis]
  l=n(l);r=n(r) if r is not None else None
  G={}
  for key,v in L.items():
   i=key[axis];assert i<=y
   for j in range(y+1):
    a=wt(i,j,y,l,r)
    if a:
     k=key[:axis]+(j,)+key[axis+1:]
     G[k]=G.get(k,0)+v*a
  L=G
 return min(L.values()) if len(L)==(m[0]+1)*(m[1]+1)*(m[2]+1) else min(0,min(L.values()))

for x0,x1,h,f in [(.30,.38,.026,.30),(.38,.50,.019,.295)]:
 q=x*x
 A=q/12-7*q**3/360-q*q/288
 u=x-n(.49)*b*q
 D=A-n(.000088)*x-n(.0842)*b*b-n(.1693)*b*(u-b)
 K=4*(n(.564)-n(.501)*b)*n(1.772)*D+2*b*n(.999)*n(h)*(x-n(.5)*b*q-b)**2-n(f)*(x-b)**2
 print(K.degrees(),float(mini(K,[3,6,0],[(0,.10),(x0,x1),(0,1)])))

from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import comb
from fractions import Fraction
from functools import lru_cache
R,t,r,A,B,e=ring('t,r,A,B,e',QQ)
def n(v): return QQ.convert(Fraction(str(v)))
@lru_cache(None)
def wt(i,j,D,l,r):
 if r==None:return comb(i,j)*l**(i-j) if j<=i else 0
 return sum(comb(i,k)*l**(i-k)*(r-l)**k*QQ(comb(j,k),comb(D,k)) for k in range(min(i,j)+1))

def calc(m,order,lo=0,hi=.3,bmax=.10,emin=-.04,emax=.005,d0=.32,d1=.082,d2=-.03,D=22,wid=4):
 m=n(m);u=1-r;p=1+u*t*t
 g=1+m*(t-1)+n(d0)*(1-t)**2
 if order==4:g+=n(d1)*(1-t)**3+n(d2)*(1-t)**4
 w=(t-1)*(1+u*t)
 G=w.diff(t)*g-w*g.diff(t)
 N=-A*u*t*(2*t*G*g+t*t*p*(G.diff(t)*g-2*G*g.diff(t)))+(p**2+r*t*(u*t*t-1))*p*g*G+u*t*p*p*g*g*w
 N+=u*t*(B*p+2*r*t)*(w-e*g)*g**2
 H=N*((p+4*u*t*t)*g+3*t*p*g.diff(t))-N.diff(t)*t*p*g
 if order==4:H=H.compose(B,r*B)
 M0=5 if order==2 else 6
 nT,nR,*_=H.degrees()
 cell=[]
 for i in range(nT+1):
  cell.append([])
  for j in range(M0+1):
   vec=[0]*5
   for (k,l,da,db,de),val in H.items():
    if k!=i:continue
    tg=4 if db and de else 3 if de else 2 if db else 1 if da else 0
    vec[tg]+=val*wt(l,j,M0,0,n(hi)*n(bmax))
   cell[i].append(vec)
 cap=n(hi)**2;floor=n(lo)**2;ea=n(emin);eb=n(emax)
 def mn(l,h):
  M=(n(10000),-1,-1)
  for i in range(D+1 if h!=None else nT+1):
   for j in range(M0+1):
    vals=[0]*5
    for k in range(nT+1):
     w=wt(k,i,D,l,h)
     for u in range(5):vals[u]+=w*cell[k][j][u]
    z,dq,db,de,df=vals
    K=z+min(floor*dq,cap*dq)+(n(bmax)**2*(min(0,db)+min(0,ea*df,eb*df)) if order==2 else n(1.018 if hi<=.3 else .343)*min(0,db+ea*df,db+eb*df))+min(ea*de,eb*de)
    M=min(M,(K,i,j))
  return float(M[0])
 return [mn(QQ(j,wid),QQ(j+1,wid)) for j in range(wid)] + ([mn(1,None)] if order==2 else [])

print(calc(.785,2,d0=.330,wid=1,D=16))
print(calc(.805,2,lo=0,hi=.38,d0=.32,wid=1,D=16,emin=-.053))
print(calc(.785,4,lo=.10,d1=.082,emin=-.04))
print(calc(.805,4,lo=.30,hi=.38,d1=.110,d2=-.045,emin=-.053))

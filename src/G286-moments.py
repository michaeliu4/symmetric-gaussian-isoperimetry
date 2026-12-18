from fractions import Fraction as f
from math import factorial,isqrt
from functools import reduce
def rt(x,up):
 d=10**20
 return f(isqrt(int(x*d*d))+int(up),d)
def M(i,p,up):
 if i>=2:return (i-1)*M(i-2,p,up)/(2*p)
 if i:return 1/(2*p)
 return rt(f(314159265358979+up,10**14)/p,up)/2
def mul(a,b):
 r=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):r[i+j]+=x*y
 return r
def add(*v):
 out=[0]*max(map(len,v))
 for a in v:
  for i,x in enumerate(a):out[i]+=x
 return out
def powp(v,n):return reduce(mul,[v]*n,[f(1)])
def Tay(v,n):return add(*(mul([f(1,factorial(i))],powp(v,i)) for i in range(n+1)))

def upper(x,b0,A,j,n,phi):
 b=f('.33492');q=1-(b*x)
 p=(2-b0*A+2*b*x/3)/2
 T=mul(Tay([0,0,0,0,-x*x/12],2),Tay([0,-b,0,-x/3],n))
 x=A
 V=mul(T,[0,0,0,q/3,q*x/18,-q*x*x*phi/3,q*x**3/(3*96)] if j==3 else [0,0,f(1,2),x/3,x*x/24])
 if j==5: V=mul(T,[0]*5+[q*q/6,q*q*x/36,-q*q*x*x*phi/6,q*q*x**3/(6*96)])
 return sum(v*M(i,p,int(v>=0)) for i,v in enumerate(V))

for j in [2,3,5]:print(j,float(upper(f('.289'),f('.34098'),f('.291'),j,10,f(1,30))))

from math import comb
def bern(P,a,b):
 n=len(P)-1
 V=add(*(mul([v],powp([a,b-a],i)) for i,v in enumerate(P)))
 return min(sum(V[j]*comb(i,j)/comb(n,j) for j in range(i+1)) for i in range(n+1))

b=f('.34098')
def boundsx(k,p=f('1.22'),deg=3):
 T=[[f(0),-b,p-1],[0,f(2,3) if k==2 else f(1,6),b/6,-f(1,3)],[0,0,-f(5,36) if k==2 else -f(7,120),-b/36,-f(1,12)],[0,0,0,0,0,-f(1,108)],[0]*6+[-f(1,2592)]]
 def mul2(u,v):
   w=[[0] for _ in range(len(u)+len(v)-1)]
   for i,P in enumerate(u):
    for j,Q in enumerate(v):w[i+j]=add(w[i+j],mul(P,Q))
   return w
 z=[[f(1)]]
 for i in range(deg,0,-1):
   z=[[x/i for x in row] for row in mul2(z,T)]
   z[0][0]+=1
 v=[sum(t*M(k+i,p,t<0) for i,t in enumerate(row)) for row in z]
 v=mul([f(1,{2:2,3:3,5:6}[k])],mul(v,powp([1,-b],{2:0,3:1,5:2}[k])))
 return v
for rho in ['1.31']:
 for de in [3]:
    v2,v3,v5=[boundsx(i,f(rho),de) for i in [2,3,5]]
    v=add(v3,mul([f('.33492')],v2))
    print(rho,de,*[round(float(bern(q,f('.289'),f('.33289'))),9) for q in (v2,add(v3,[0,f('.090')]),add(v,[0,f('.09')]))],float(bern(v5,f('.289'),f('.291'))))


from fractions import Fraction as f
from math import factorial,isqrt
from functools import reduce
def rt(x,up):
 d=10**20
 return f(isqrt(int(x*d*d))+int(up),d)
def M(i,p,up):
 if i>=2:return (i-1)*M(i-2,p,up)/(2*p)
 if i:return 1/(2*p)
 return rt(f(314159265358979+up,10**14)/p,up)/2
def mul(a,b):
 r=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):r[i+j]+=x*y
 return r
def add(*v):
 out=[0]*max(map(len,v))
 for a in v:
  for i,x in enumerate(a):out[i]+=x
 return out
def powp(v,n):return reduce(mul,[v]*n,[f(1)])
def Tay(v,n):return add(*(mul([f(1,factorial(i))],powp(v,i)) for i in range(n+1)))

def upper(x,b0,A,j,n,phi):
 b=f('.31766');q=1-(b*x)
 p=(2-b0*A+2*b*x/3)/2
 T=mul(Tay([0,0,0,0,-x*x/12],2),Tay([0,-b,0,-x/3],n))
 x=A
 V=mul(T,[0,0,0,q/3,q*x/18,-q*x*x*phi/3,q*x**3/(3*96)] if j==3 else [0,0,f(1,2),x/3,x*x/24])
 if j==5: V=mul(T,[0]*5+[q*q/6,q*q*x/36,-q*q*x*x*phi/6,q*q*x**3/(6*96)])
 return sum(v*M(i,p,int(v>=0)) for i,v in enumerate(V))

for j in [2,3,5]:print(j,float(upper(f('.279'),f('.32285'),f('.280'),j,10,f(1,30))))

from math import comb
def bern(P,a,b):
 n=len(P)-1
 V=add(*(mul([v],powp([a,b-a],i)) for i,v in enumerate(P)))
 return min(sum(V[j]*comb(i,j)/comb(n,j) for j in range(i+1)) for i in range(n+1))

b=f('.32285')
def boundsx(k,p=f('1.22'),deg=3):
 T=[[f(0),-b,p-1],[0,f(2,3) if k==2 else f(1,6),b/6,-f(1,3)],[0,0,-f(5,36) if k==2 else -f(7,120),-b/36,-f(1,12)],[0,0,0,0,0,-f(1,108)],[0]*6+[-f(1,2592)]]
 def mul2(u,v):
   w=[[0] for _ in range(len(u)+len(v)-1)]
   for i,P in enumerate(u):
    for j,Q in enumerate(v):w[i+j]=add(w[i+j],mul(P,Q))
   return w
 z=[[f(1)]]
 for i in range(deg,0,-1):
   z=[[x/i for x in row] for row in mul2(z,T)]
   z[0][0]+=1
 v=[sum(t*M(k+i,p,t<0) for i,t in enumerate(row)) for row in z]
 v=mul([f(1,{2:2,3:3,5:6}[k])],mul(v,powp([1,-b],{2:0,3:1,5:2}[k])))
 return v
for rho in ['1.31']:
 for de in [3]:
    v2,v3,v5=[boundsx(i,f(rho),de) for i in [2,3,5]]
    v=add(v3,mul([f('.31766')],v2))
    print(rho,de,*[round(float(bern(q,f('.279'),f('.31588'))),9) for q in (v2,add(v3,[0,f('.090')]),add(v,[0,f('.09')]))],float(bern(v5,f('.279'),f('.280'))))


from fractions import Fraction as f
from math import factorial,isqrt
from functools import reduce
def rt(x,up):
 d=10**20
 return f(isqrt(int(x*d*d))+int(up),d)
def M(i,p,up):
 if i>=2:return (i-1)*M(i-2,p,up)/(2*p)
 if i:return 1/(2*p)
 return rt(f(314159265358979+up,10**14)/p,up)/2
def mul(a,b):
 r=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):r[i+j]+=x*y
 return r
def add(*v):
 out=[0]*max(map(len,v))
 for a in v:
  for i,x in enumerate(a):out[i]+=x
 return out
def powp(v,n):return reduce(mul,[v]*n,[f(1)])
def Tay(v,n):return add(*(mul([f(1,factorial(i))],powp(v,i)) for i in range(n+1)))
def upper(x,d,j):
 b=f(lmin);q=1-(d if j==2 else b*x)
 p=(1+q+2*b*x/3)/2
 T=mul(Tay([0,0,0,0,-x*x/18],2),Tay([0,-b,0,-x/3],8))
 V=mul(T,[0,0,0,q/3,q*x/18] if j==3 else [0,0,f(1,2),x/3,x*x/18])
 return sum(v*M(i,p,int(v>=0)) for i,v in enumerate(V))
from math import comb
def bern(P,a,b):
 n=len(P)-1
 V=add(*(mul([v],powp([a,b-a],i)) for i,v in enumerate(P)))
 return min(sum(V[j]*comb(i,j)/comb(n,j) for j in range(i+1)) for i in range(n+1))
def lower(a,H,k):
 b=f(bmax);p=f(5,4)
 def m(i,u=0):return M(i+k,p,u)/M(k,p,1-u)
 A=[(p-1)*m(2)-b*m(1,1),
 b*m(2)/6-m(3,1)/3+m(1)*(f(2,3) if k==2 else f(1,6)),
 -b*m(3,1)/36-m(4,1)/12-m(2,1)*(f(1,6) if k==2 else f(7,120)),
 -m(5,1)/108,-m(6,1)/2592]
 tr=add(mul([M(k,p,0)/({2:2,3:3,5:6}[k])],mul(Tay(A,3),powp([1,-b],{2:0,3:1,5:2}[k]))),[0,f('.095')] if k==3 else [0]);
 if k==5:tr=mul(tr,[1-f('.75')*a,f('.75')])
 return bern(tr,a,H if k==5 else f(amax))
def radial(z,U,V,m,y,a,b):
 d=[1,0,-1];v=[1,0,1];h=add(mul([z],d),[0,2]);X=add(mul([U],d),v);Y=add(mul([V],d),v)
 P=mul([m],mul(powp(v,5),mul(powp(X,2),powp(Y,2))))
 for k in range(5):
  i=k+1
  u=U if k%2==0 else V
  c=(-y)**k/factorial(k)*[f('1.253315'),1,f('1.253315'),2,3*f('1.253315')][k]/(2*u**(i+2))
  L=add(*(mul([2*(j+1) if j<i else i],mul(powp(mul([u],d),i-j),powp(v,j))) for j in range(i+1)))
  P=add(P,mul([-c],mul(mul(mul(h,d),powp(v,5-i)),mul(L,powp(Y if u==U else X,2)))))
 return bern(P,a,b)
import sympy as sp
r,u=sp.symbols('r u')
def density(x,y,k):
 x,y,k=map(sp.Rational,[x,y,k]); w=r/x
 t=1+r/3+r*r/(36+6*r)
 j=1/t+r
 j0=j/t**2
 j1=j*(j-t)*2*t/(t*t-1)
 c=1+y*w
 z=(t-1)*w*(sp.Rational(lmin)+(t+1)*w/2)
 for i,A in enumerate([2*c*(c-j0)*(1+z/3)-(c-j1)**2,c*(1+z)-j1,c*(1+z+z**2/2+z**3/6)-j0-j1*z]):
  R=sp.Poly(sp.cancel(A).as_numer_denom()[0],r)
  assert not R.nth(0)
  R=sp.Poly(sum(a*(k*u)**(j-1)*(1+u)**(R.degree()-j) if i==0 else a*(k+u)**(j-1) for (j,),a in R.terms()),u)
  print(R.degree(),float(min(R.all_coeffs())/R.nth(0)),R.nth(0)>0)

for lmin,bmax,amax,B,sk,U0,U1 in [('.33492','.34098','.291','.0993','.255','1.3786','1.3797'),('.31766','.32285','.280','.0905','.245','1.3818','1.3826')]:
 x=f('.279')
 density(amax,str(sp.Rational(lmin)-sp.Rational(sk)),'.405')
 print('radial',*[float(radial(f('.955'),f(U0),f(U1),f('.131'),f(sk),f(i,5),f(j,5))) for i,j in [(0,1),(1,2),(2,5)]])
from sympy import Rational as r, symbols, binomial, Poly
s=symbols("s")
def row(xs):return [r(x) for x in xs.split()]
def bern(p,cuts):
    a=Poly(p,s)
    xs=[]
    for u,v in zip(cuts,cuts[1:]):
        A=Poly(a.as_expr().subs(s,u+(v-u)*s),s); d=A.degree()
        z=min(sum(A.nth(j)*binomial(k,j)/binomial(d,j) for j in range(k+1)) for k in range(d+1))
        xs.append(float(z))
        assert z>0
    print(a.degree(),xs)


for v in [".289 .33492 .935 .37 .951",".279 .31766 .942 .35 .955"]:
 a0,l,m,nu,T=row(v)
 c=1-a0*(s+l)
 M=(s-m)*(nu*m*m+(s+m)*(s-a0-r('.35')))
 bern(r('1.08')*(s-(1-c)*T)**2-c*M,row('1.8 2.2 2.5 3.3'))

from math import comb,factorial
from sympy.polys.rings import ring
from sympy import QQ
from functools import lru_cache
R,z,l,x,m,b,e,h=ring("z l x m b e h",QQ)
def q(t):return QQ(str(t))
@lru_cache(None)
def I(j,t):
 y=q(t)
 p=sum((-1)**k*y**(2*k+j+5)/(factorial(k)*(2*k+j+5)) for k in range(75))
 r=p-y**(150+j+5)/(factorial(75)*(150+j+5))
 den=10**12
 v=int(p*den*8/(3*q('1.77245385090551602729816')))
 lo=int(r*den*8/(3*q('1.77245385090551602729817')))
 assert v-lo<1e-9*lo+5
 return QQ(lo,den),QQ(v+1,den)
def integ(P,j,t=3.2,upper=False):
 ans=R.zero
 for (k,*p),coef in P.items():
  key=(0,*p);ans[key]=ans.get(key,0)+coef*I(2*j+k,t)[bool(coef<0)^upper]/(2**j*factorial(j))
 return ans
@lru_cache(None)
def M(j,k,n,u,v):
 u,v=q(u),q(v)
 return sum(comb(j,i)*u**(j-i)*(v-u)**i*comb(k,i)/QQ(comb(n,i)) for i in range(min(j,k)+1))
def bern(P,*args):
 # args l x m b e h
 a=P.copy()
 for i,(u,v) in reversed(list(enumerate(args,1))):
  n=P.degree(R.gens[i]);r={}
  for key,c in a.items():
   for k in range(1 if u==v else n+1):
    dest=key[:i]+(k,)+key[i+1:]
    r[dest]=r.get(dest,0)+c*M(key[i],k,n,u,v)
  a=r
 key=min(a,key=a.get)
 return round(float(a[key]),8)
y=l*z;full=R.zero;parts=[]
for r in [-1,1]:
 H=1+r*(q(.16)*x*y**3-q(1.6)*x*y-q(.45)*m*y)+q(.18)*x*x*y*y
 D=x**2*y**4/4+x**4*y**6/6+q(.164)*x**6*y**8+q(.4)*b*b
 T=x*y**3/3+x**3*y**5/5+q(.1428 if r==1 else .186)*x**5*y**7+b*(h-e*z)
 W=r*(q(.021)*z**3+q(.04)*(q(.89)-z))-q(.002)*z**4
 E=sum(W**k/factorial(k) for k in range(14))
 full+=H*(E*(1+(-D+r*T)/2-W))-H**2*(1+r*q(.8)*x*y)**2*(1+r*q(.8)*m*y)/2
 parts.append(H)
loss=(parts[0]**2+parts[1]**2)*m*x*y**4/8
base=q(3.2)
for j in range(4):
 A=integ(full,j)
 for ma,mb in [(0,.15),(.15,.28),(.28,.4),(.4,.532)]:
  G=A.copy()
  prev=R.zero
  for v in [1.75,2.1,2.6,3.2]:
   V=min(q(.15)*q(mb),q(.058))
   w=q(v);d=(1-q(.12)*w)**2*(1-q(.8)*q(mb)*w)
   o=min(1,QQ(1,2)+V*w**4/(48*d)) if d>0 else 1
   G-=o*(integ(loss,j,v,True)-prev);prev=integ(loss,j,v)
  if mb>.39:
   # excess max(.8my-1,0) <= m l (.8z-1/mb)+
   ex=parts[0]**2*(1-q(.8)*x*y)**2*m*l*(q(.8)*z-1/q(mb))/2
   G-=integ(ex,j,upper=True)-integ(ex,j,QQ(5,4)/q(mb))
  for lr,er in [((0,1),(1,1.42)),((.8,1),(1,1.17)),((1,1),(.58,1)),((1,1),(.83,1))]:
   if j and lr[0]!=1:continue
   print(j,ma,er,bern(G,lr,(.1,.15),(ma,mb),(.065,.10),er,(.88,.90)),flush=True)

U,s=ring("s",QQ)
for lo,hi,rows in [(1,1.2,[[.992,1.175,.892,.52],[1.028,1.138,.671,.216]]),(1.2,1.7,[[.985,1.163,.881,.521],[1.016,1.142,.785,.388],[1.043,1.121,.651,.201]])]:
 for r in rows:
  F=sum((QQ(str(r[i]))*q(.75) if i<4 else 0)*s**(10-2*i)*(s*s-1)**i for i in range(4))
  F-=q(.710)*sum(s**(10-2*i)*(s*s-1)**i*q(1.08)**i/factorial(i)/(1 if i<5 else q(.881)) for i in range(6))
  F-=s**11*(q(.03)*s**4 if lo==1 else q(.06))
  print('bern',lo,r,min(sum(v*M(j,k,F.degree(),lo,hi) for (j,),v in F.items()) for k in range(F.degree()+1)).__float__())
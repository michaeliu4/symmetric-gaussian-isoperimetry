from sympy.polys.rings import ring
from sympy import QQ
from math import comb
from itertools import product
from functools import lru_cache
R,u,v,h,j=ring('u,v,h,j',QQ)
from fractions import Fraction
def f(x):
 r=Fraction(str(x));return QQ(r.numerator,r.denominator)
@lru_cache(None)
def row(n,N):return [[comb(m,k)*comb(N,m)//comb(N,k) for k in range(min(n,m)+1)] for m in range(N+1)]
def ctrl(p,nn=(0,0,0,0)):
 c,p=p.clear_denoms(); z=list(map(int,p.degrees())); d={k:int(x) for k,x in p.items()}
 for r in range(4):
  if not z[r]:continue
  y={}; n=z[r];z[r]=0;N=max(nn[r],n)
  for k in product(*[range(m+1) for m in z]):
   b=k[:r];a=k[r+1:]; ar=[d.get(b+(i,)+a,0) for i in range(n+1)]
   if not any(ar):continue
   for i,xx in enumerate(row(n,N)):y[b+(i,)+a]=sum(t*w for t,w in zip(ar,xx))
  z[r]=N;d=y
 val=min(QQ(x,c*comb(z[0],k[0])*comb(z[1],k[1])*comb(z[2],k[2])*comb(z[3],k[3])) for k,x in d.items())
 assert len(d)==(z[0]+1)*(z[1]+1)*(z[2]+1)*(z[3]+1)
 assert val>0; return float(val)
def run(yl,yh,aa,tt):
 y=f(yl)+u*(f(yh)-f(yl));E=f(.9854)-y
 b=f(.2591)+v*f(.0029);L=f(2.22)*E*h
 g=f(.5059)-f(.0172)*(y+L);G=2+b*b*(y+L)
 w=f(.535) if aa else f(.482)-f(.81)*(y-f(.77))
 gamma=f(.281)+f(.42)*(y-f(.66)) if aa else f(.367)+f(1.14)*(y-f(.77))
 eps=(1+b*y)*(y-g)*w*w;e=(1+b*g)*(1-w)**2; V=g+2*w*(y-g)+w*w*(g-(2+b*y)*y)
 def zw(t):
  k0=g*(1+b*t)**2*gamma
  k1=f(.475)*((V-g*gamma)*(1+b*t)**2+e*(y-t)*(2+b*(y+t)))
  return k0,k1
 cap=f(1.64);m=f(1.284)
 t=g+(cap-g)*j
 k0,k1=zw(t)
 t1=f(1.04);tlo=g+(t1-g)*j;a0,a1=zw(tlo)
 Q=t*(G*t-1)+f(.414)*(2*t-1)**2-f(.38)*f(.0158)
 S=(t-g)*((1-w*(1+b*y))*t-y)**2
 ps=f(1.90)*gamma*g*S*(1+b*t)**3-Q*k1*k1-f(.40)*j**8*k1
 # K, tK, t(1+K), cutoff
 tests=[-zw(cap)[1],f(1.36)*k0-k1,(f(2.22)-f(1.30)*t)*k0-k1,f(.67)*k0-t*k1,f(1.64)*k0-t*(k0+k1),tlo*(a0+a1)-f(1.04)*a0,ps]
 a=0 if aa else f(.016)+f(.15)*(y-f(.77))
 for o,m in product([.690,.728],[m] if aa else [m,f(1.274)-f(.40)*(y-f(.79))]):
  W=(1+b/f(o))*E-b/f(o)*L-f(.93)*b*E**2
  W=(1-a)*W+a*(f(.343)*(m-1+b*b*y)+f(1.371)*L)
  tests.append(m*g-(g+eps)*(1-b*b*y)-V*b*b*L-e*W-g*gamma*b*b*(f(.985)*(m-1+b*b*y-b*b*L)+f(4.95)*L))
 for i,z in enumerate(tests):
  c=ctrl(z,(30,0,0,tt));print(yl,i,c,flush=True)
  assert c>0
for r in [(.63,.71,1),(.71,.82,0)]:run(*r,20)

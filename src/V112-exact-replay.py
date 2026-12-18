# V112 exact sign checker (Python, NumPy object integers, Sympy).
from sympy.polys.rings import ring
from sympy import QQ
from math import comb,lcm
from functools import lru_cache
from itertools import product
from fractions import Fraction as F
R,w,z=ring("w,z",QQ)
o=R(1)
def q(a):return QQ(F(str(a)).numerator,F(str(a)).denominator)
def row(*a):return tuple(map(q,a))
@lru_cache(None)
def M(u,v,n):
 # coefficients of binomial homography of w^i
 d=lcm(int(u.denominator),int(v.denominator));l=int(u*d);r=int(v*d)
 P=[comb(n,k) for k in range(n+1)]
 L=[P]
 for i in range(n):
  B=[l*P[0]]
  for k in range(1,n+1):B.append(l*P[k]+r*P[k-1]-B[-1])
  P=B;L.append(P)
 return d**n,[[u*d**(n-i) for u in r] for i,r in enumerate(L)]

import numpy as np
def bern(f,us,vs,n=8):
 # us=z, vs=y; vs[1] None for ray
 m=135 if vs[1]!=None else 110
 U,B=M(*us,n)
 D=lcm(*(int(x.denominator) for x in f.values()))
 a=np.empty((m+1,n+1),dtype=object);a.fill(0)
 for (j,i),c in f.items():a[j,i]=int(c*D)
 a=a@np.array(B,dtype=object)
 if vs[1]!=None:
    V,C=M(*vs,m);d=V*D*U
    v=np.array([d*comb(m,j) for j in range(m+1)],dtype=object)
 else:
    l=vs[0];dv=int(l.denominator);pv=int(l.numerator)
    C=[[comb(i,j)*pv**(i-j)*dv**(m-i+j) if i>=j else 0 for j in range(m+1)] for i in range(m+1)]
    v=np.array([dv**m*D*U]*(m+1),dtype=object)
 ii=np.flatnonzero(np.any(a,axis=1)); a=np.array(C,dtype=object)[ii,:].T@a[ii,:]
 assert all(int(vv)==vv and vv>=0 for vv in a.flat)
 rates=a/(v[:,None]*np.array([comb(n,i) for i in range(n+1)],dtype=object)[None,:])
 return float(rates.min()),np.unravel_index(np.argmin(rates),rates.shape),float(rates[rates!=0].min())
def calc(i,b,N,xd,xu,W,zl,zu,tight=False,outer=False):
 b2=q(.2)*b-q(.01)
 x=((q(1.53) if N!=q(.25) else q(1.495))-q(1.30)*z) if tight else R(xu)
 u=q(.68) if N==q(.15) else q(.5)
 v=q(.0068) if N==q(.25) else q(.01)
 r=R(1) if outer else ((z-q(.10))/q(.83))**2
 a=q(.905);l=q(1.0015)
 s=w**20
 s2=s if i==0 else R(2)
 f=r*(q(.49)+q(.57)*(s-1)-q(.35)*(l**10-1))+(1-r)*(q(.27)+q(.67)*s)
 H=r*a+(1-r)*w**15*(q(1.28)-q(.25)*s2)
 A=q(1.06)*(q(.75)*a)**2/q(1.7)
 p0=(1-a*a+A)*w**34-A+(q(.57)**2+q(.0065))*(w**70-w**34)/q(1.8)-(q(.57)**2-q(.22)**2)*w**34*(l**18-1)/q(1.8)
 P=r*(p0+(q(.004) if N==0 else q(.00155))*w**30)+(1-r)*w**30*(q(.4489)*s*s+q(.08)*s*s2)
 if N==0: F0=q(1.084)+q(.91)*(s2-q(1.7)); nx=q(.001)
 else:
    F0=(q(1.12)+q(.085)*(xd-q(.1))+q(.18)*(b-q(.065)) if N==q(.10) else q(1.175))+q(1.04)*(s2-q(1.7))+q(.79)*([R(0),s-2,R(q(.5)),R(q(.5))][min(i,3)])
    nx=N*(x-b)**2
 L=F0-nx+(s*s-1)*(f*f-q(.49)**2)+b2*u*(q(.1077)*(s*s-1)+q(.977)*(f-q(.49)))
 if not outer:
    L+=2*(f-q(.516)*(s*z+v))**2
    L-=q(2.4)*s**3*(q(.93)-z)*(b*x*z-b2*u)
 L-=b*s**3*(q(.151)*(1-x) if N>q(.10) and i>=3 else x*q(.0871))
 L-=q(.0065)*(s+1)*(s-q(.95))**2+([q(.02)*(s-1)**4]*3+[q(.11)*s])[min(i,3)]
 if N!=0: L+=r*q(.106)*b*(s*s-1)
 den=1-q(.10)*s*x if i!=4 else R(q(.60))
 P=den*(L*w**30-(s*s-1+b*x*s)*P)-H**2*((s*s-1)*den+b*x*s**3)
 if i==0 and W>0 and (zl>=q(.7) or outer):
    t=R(q(.93)) if outer else z
    P=P*(q(1.32)-t*t)+W*w**10*(t*xd-q(.1))**2*den
 return P
bands=[(0,0,.1,0),(.10,.1,.25,0),(.10,.25,.3,.138),(.10,.30,.325,.42),(.10,.325,.35,.42),(.10,.35,.365,.47),(.10,.365,.375,.47),(.10,.375,.38,.47),(.10,.38,.40,.63),(.10,.40,.42,.615),(.10,.42,.44,.615),(.10,.44,.50,.54),(.15,.5,1,0),(.25,.5,1,0)]
def runone(k,i,b):
 N,xd,xu,W=map(q,bands[k])
 M0=q(1.53) if N!=q(.25) else q(1.495)
 C1,C2=[(M0-x)/q(1.30) for x in (xu,xd)]
 cuts=set([q(t) for t in [.10,.20,.30,.40,.475,.55,.65,.70,.75,.79,.82,.84,.87,.89,.91,.93]]+[C1,C2])
 cuts=sorted(t for t in cuts if q(.1)<=t<=min(C2,q(.93)))
 val=100.
 for z0,z1 in zip(cuts,cuts[1:]):
    f=calc(i,b,N,xd,xu,W,z0,z1,tight=z0>=C1)
    a,d,e=bern(f,[z0,z1],vr[i])
    val=min(val,e)
    if a<0: print('neg',k,i,float(b),float(z0),float(z1),a,tuple(map(int,d)),flush=True)
 if C2>q(.93):
    f=calc(i,b,N,xd,min(xu,M0-q(1.30)*q(.93)),W,q(.93),q(.93),outer=True)
    a,d,e=bern(f,[q(.93),q(.93)],vr[i])
    val=min(val,e)
    if a<0: print('outer',k,i,float(b),a,tuple(map(int,d)),flush=True)
 return val
vr=[[q(1.02688),q(1.03527)],[q(1.03526),q(1.04689)],[q(1.04688),q(1.05647)],[q(1.05646),q(1.07178)],[q(1.07177),None]]
for i in range(5):
 for k in range(len(bands)):
    print(i,k,*[runone(k,i,q(b)) for b in [.065,.10]],flush=True)

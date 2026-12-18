import sympy as S
from sympy import Rational as R,Poly
from math import comb,lcm
import numpy as np
b,x,t=S.symbols('b x t')
from functools import cache
@cache
def bintrans(n,l,r):
 l=R(l)
 if r==None:r1=R(1)
 else:r1=R(r)-l
 m=lcm(l.q,r1.q)
 h=lcm(*(comb(n,i) for i in range(n+1)))
 mat=np.empty((n+1,n+1),object)
 for j in range(n+1):
  for i in range(n+1):
   m0=int(l*m);m1=int(r1*m)
   mat[j,i]=sum(comb(i,k)*m0**(i-k)*m1**k*m**(n-i)*comb(j,k)*(h//comb(n,k)) for k in range(min(j,i)+1)) if r!=None else (comb(i,j)*m0**(i-j)*m**(n-i+j)*h if i>=j else 0)
 return mat,h*m**n
def bounds(poly,vars,degs,steps):
 p=Poly(poly,*vars).clear_denoms(convert=True)
 a=np.zeros(tuple(1+i for i in degs),dtype=object)
 for e,v in p[1].terms():a[e]=int(v)
 for i,(n,s) in enumerate(zip(degs,steps)):
  M,k=bintrans(n,*s); a=np.moveaxis(np.tensordot(M,a,axes=(1,i)),0,i)
  if not i:div=int(p[0])
  div*=int(k)
 assert a.min()>0
 return int(a.min())/div




g=R('.90')*t-R('.40')*t**2-R('.24')*t**3+R('.24')*t**4
e=R('.607');q=t*t;eps=R('.00088');x0=R('.030');c=R('.00273');b=R('.00270')
h0=R('.93');f0=e;P0=R('.1351')
def inte(p,x):return S.integrate(S.expand(p),(t,x,t))
def test(l,r,h,f,P,m,a=0):
 m=R(m);a=R(a)
 U=(1-q)*(h*h-f*f+e*e+t*P)+4-m*(1+t)*(t-1)**2
 nu=((1+q)*U**2-32)
 if l==1 or r==1:nu=S.cancel(nu/(t-1)**2)
 aux=R('.00285') if l>=R('2.29') else 0
 aq=(q-1)*(1 if l>=1 else -1)
 N=(m-aux-eps)*(1+t)*(t-1)**2-6*b*b-eps*(1+t)*(b*b/4+b*(t-1)*int(bool(l>=1)))
 N-=aq*(R('.0004')*t+R('.000014'))
 J=R('.046')*b*t**3+aq*c*t*h*h+b*t*(R('1.011')*h*h+t*(P+R('.0004')))
 checks=[nu]
 if l>=R('.8') and l<R('1.11'):
  checks.extend([N+x0**2*a-x0*J,2*x0*a-J])
 elif a: checks.append(4*N*a-J**2)
 else:checks.append(N-J)
 def low(p):return float(bounds(S.expand(p),[t],[S.degree(p,t)],[(l,r)]))
 vals=[low(u) for u in checks]
 assert min(vals)>0
 print(float(l),float(r) if r else None,float(m),vals)
left=[(0,'.375','.008',0),('.375','.5','.008','.028'),('.5','.8','.008','.060'),('.8','.9','.008','.155'),('.9',1,'.008','.174')]
hl=h0-inte(g,1);fl=e+R('.43')*(h0-hl)
Pl=P0+inte((R('1.1849')+c*t)*g*g,1)
for l,r,m,a in left:test(R(l),R(r),hl,fl,Pl,m,a)
right=[(1,'1.002','.61','.08','.178'),('1.002','1.11','.3473','.010','.173'),('1.11','1.16','.3473','.008','.170'),('1.16','1.4','.3288','.006','.127'),('1.4','1.7','.2927','.005','.078'),('1.7','1.95','.2445','.005','.040'),('1.95','2.2','.2445','.005','.0095'),('2.2','2.29','.2445','.00675',0),('2.29','2.35','.2445','.009',0),('2.35','2.8','.18','.0085',0),('2.8','3.35','.15','.008',0),('3.35','4','.10','.0078',0),('4',None,0,'.007',0)]
for l,r,d,m,a in right:
 l=R(l);r=R(r) if r else None;d=R(d);v=R('.215') if l==1 else e
 h=h0-d*(t-l);f=f0+v*(t-l);P=P0+inte((1+c*t)*d*d+v*v,l)
 test(l,r,h,f,P,m,a)
 if r:
  h0=h.subs(t,r);f0=f.subs(t,r);P0=P.subs(t,r)
  print('h, P',float(h0),float(P0))

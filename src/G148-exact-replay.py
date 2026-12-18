"""G147–149 exact Bernstein sign check. Python, SymPy + NumPy object integers.
All transforms before the final division by the positive common denominator
are exact integer operations; the displays are for reference. No optimization.
"""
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
 return int(a.min()),div




g=R('.90')*t-R('.40')*t**2-R('.24')*t**3+R('.24')*t**4
P=R('.1351')+S.integrate(R('1.1849')*g*g,(t,1,t))
print('G147 P budget:')
for l,r in [[0,'.1'],['.1','.2'],['.2','.5'],['.5',1]]:
 i,d=bounds(P-R('.00109')-t*(R('.003')+R('.62')*R('.00601')+R('1.781')*R('.055')*t*t),[t],[9],[(l,r)])
 print(l,r,i/d)
print('G148 U squared residual; quadratic tests:')
e=R('.607');a=R('.93');delta=R('.0005');sm=R('.012')
for j in range(3):
 g=R('.90')*t-R('.40')*t**2-R('.24')*t**3+R('.24')*t**4
 hp,fp=[(-g,R('.43')*g),(-R('.36')+R('.15')*(t-1),e),(R(0),e)][j]
 def integrate(expr):return S.integrate(S.expand(expr),(t,1,t))
 if j<2:
  h=a+integrate(hp);f=e+integrate(fp);P=R('.1351')+integrate(hp**2+fp**2)
 else:
  h=h.subs(t,R('3.4'));P=P.subs(t,R('3.4'))+(t-R('3.4'))*e**2

 X,Y=[(0,1),(1,R('3.4')),(R('3.4'),None)][j]
 cuts=[[0,'.5','.8','.9',1],[1,'1.15','1.3','1.5','1.75',2,'2.2','2.29','2.5','3.4'],['3.4',None]][j]
 md=[['.008','.008','.008','.008'],['.009','.006','.00325','.00325','.00325','.005','.0075','.0075','.011'],['.017']]
 args=[['0','.060','.155','.174'],['.170','.151','.116','.072','.034','.0095','0','0','0'],['0']]
 for i,(l,r) in enumerate(zip(cuts,cuts[1:])):
  c=R(md[j][i]);w=R(args[j][i])
  q=t*t
  U=(1-q)*(h*h-f*f+e*e+t*P)+4-c*(1+t)*(t-1)**2
  nu=((1+q)*U**2-32)
  if l==1 or r==1:nu=S.cancel(nu/(t-1)**2)
  aux=R('.00285') if j==2 or j==1 and i>=7 else 0
  N=(c-aux-delta)*(1+t)*(t-1)**2-R('.000006')-delta*(1+t)*(R('.000001')+R('.001')*(t-1)*int(j>0))
  aq=(q-1)*(1 if j>0 else -1)
  N-=aq*((R('.000085')+R('.0008')*(t-1)*(1 if j>0 else -1) if l in ['.9',1] else R('.0005'))*t+R('.000002'))
  J=R('.000046')*t**3+aq*R('.00101')*t*h*h+R('.001')*t*(R('1.0041')*h*h+t*(P+R('.00030')))
  checks=[nu]
  if w:
   checks.extend([N+sm**2*w-sm*J,2*sm*w-J] if l in ['.8','.9',1] else [4*N*w-J**2])
  else:checks.append(N-J)
  def low(a): return bounds(S.expand(a),[t],[S.degree(a,t)],[(l,r)])
  print(l,r,[i/d for i,d in map(low,checks)])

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

from sympy.polys.rings import ring
import json

def berncoef(m):
 M=np.zeros((m+1,m+1),object)
 for j in range(m+1):
  for i in range(j+1):
   M[j,i]=(-1)**(j-i)*comb(m,i)*comb(m-i,j-i)
 return M
def recover(G,j):
 arr=np.array(G,dtype=object)[:,:,j]
 for i,m in enumerate(arr.shape):
  arr=np.moveaxis(np.tensordot(berncoef(m-1),arr,axes=(1,i)),0,i)
 return arr
def exact(F,cuts):
 n,Q=F.clear_denoms()
 arr=np.zeros(tuple(k+1 for k in Q.degrees()),object)
 for u,v in Q.items():arr[u]=int(v)
 def rec(arr,n,i):
  if i==len(cuts):return R(min(arr.flat),n)
  cs=cuts[i]
  if arr.shape[i]==1:return rec(arr,n,i+1)
  def cur(l,r):
   M,h=bintrans(arr.shape[i]-1,l,r)
   a=np.moveaxis(np.tensordot(M,arr,axes=(1,i)),0,i)
   return rec(a,n*h,i+1)
  return min(cur(l,r) for l,r in zip(cs,cs[1:]))
 return rec(arr,int(n),0)

from sys import argv
Tc,X,Z,Y,s=ring('X Z Y s',S.QQ)
c=R
b=c('.25083')+c('.00259')*Z;y=Y;B=b*b*y;q=s*s
e=c('.49')-c('.11')*B-c('.0275')*B**2-c('.015')*B**3
kts=[0,200,330,500,600,700,730,760,800,840,870,900,940]
def spl(S,T,s0):
 i=max(i for i in range(len(S)) if S[i]<=s0)
 return (c(T[i])+c(T[i+1]-T[i])*(1000*s-S[i])/c(S[i+1]-S[i]))/10**5
def arms(i):
 omega=spl([0,330,700,760,840,900,940],[0,100,-230,-90,-6,0,0],i)
 U=spl(kts,[0,1000,1000,1000,645,530,532,487,321,149,30,9,0],i)
 W=spl(kts,[0,531,509,616,407,346,408,404,274,111,3,-2,0],i)
 f=c('.27')+c('.22')*s+(c('.12')*(1-s/c('.70')) if i<700 else 0)
 h=c('1.28')-c('.155')*s-c('.235')*q-U
 p=s*(c('.128')-c('.024')*s+c('.1039')*q)+W+omega
 return f,h,p
def rho(row,x,i):
 if row<=1:D=-c('.08')*x
 elif row==2:D=-c('.045')*c('.25820')-c('.035')*x
 else:D=-c('.045')*c('.25820')-c('.035')*c('.30')
 D+=-c('.055641')+c('.21')*b*b*(Y-c('.5'))
 if row<=1 and i>=770:
  cc=c('.008198') if row==0 else c('.258198')-x
  D+=c('.2064')*cc*(s-c('.77'))/c('.196')
 return D

def controls(P,cuts):
 deg=tuple(map(max,zip(*(q.degrees() for q in P))))
 factors=[bintrans(n,l,r) for n,(l,r) in zip(deg,cuts)]
 d=[]
 for q in P:
  r,Q=q.clear_denoms()
  V=np.zeros(tuple(k+1 for k in deg),object);r=int(r)
  for ix,v in Q.items():V[ix]=int(v)
  for h,(M,D) in enumerate(factors):
   V=np.moveaxis(np.tensordot(M,V,axes=(1,h)),0,h)
   r*=D
  d.append(V*10**12//r)
 assert max(abs(int(v)) for v in np.array(d,dtype=object).flat)<2**63
 return np.array(d).astype(np.int64)
def cut(V,i):
 a=np.moveaxis(V,i,0);b=a.copy();c=a.copy()
 for j in range(1,len(a)):
  a=(a[1:]+a[:-1])//2
  b[j]=a[0];c[-1-j]=a[-1]
 return np.moveaxis(b,0,i),np.moveaxis(c,0,i)
def probe(P,cuts):
 V=controls([h/64 for h in P],cuts)
 assert abs(V).max()<=10**12
 def visit(V,depth=0,wt=[4,1,1,2]):
  score=V[0].min()
  for i in [1,3]:
   m=V[i]<0
   if V[i+1].min()<0:score=-1
   elif m.any():
    C=V[i+1][m]
    if C.min()<1000000:score=-1
    else:
     B=-V[i][m]//1000+1
     score=min(score,(V[0][m]-B*B//(4*(C//1000000))-1).min())
  if score>0 or depth==10:return score,1
  i=int(np.argmax(wt));ww=list(wt);ww[i]/=2
  x,y=map(lambda W:visit(W,depth+1,ww),cut(V,i+1))
  return min(x[0],y[0]),x[1]+y[1]
 return visit(V)
for i in (1,2,3):
 G=json.loads(open(argv[i]).read())
 T=Tc.from_dict({(j,k,0,m):c(v,10**13) for (j,k,m),v in np.ndenumerate(recover(G,0)) if v})
 x0,x1=[(140,250),(250,300),(300,380)][i-1]
 x=c(x0,1000)+c(x1-x0,1000)*X
 v=b*x;d=1-q-v*s;L=1-v*s
 Sbar=1-v/2+v**2/8
 long=c('28')*(1+s)-c(1,15)/c('.00288')
 for row in [[0],[1,2],[3]][i-1]:
  lx=[0,0,c('.164'),0][row];ux=[1,c('.164'),1,1][row]
  dc=c('.25')-x if row==0 else (c('.000002') if row==1 else x-c('.258198'))
  core=L*long*(T-c('.003')*(1+s)*(Sbar-s)**2)-L*q*(1+s)*dc**2
  for r,t in zip(sorted(kts+[720,770]),sorted(kts+[720,770])[1:]):
   f,h,p=arms(r);P=p+s*rho(row,x,r)
   score=core+long*(d*(h*h+L*s*P)+L*((q-1)*(f*f-e*e)+2*B*e*(f-e)))

   hH=c('1.28')-c('.35')*s+c('.04375')*q
   pH=s*(c('.67')**2+c('.35')**2*(1-c('.125')*s))
   fH=c('.39')+c('.67')*s
   dh=hH-h;df=fH-f
   xc=(x-c('.2582'))/c('.1218')
   tau=xc*(c('1.35')-c('.35')*xc) if row>=2 else Tc.zero
   ze=c('.68')+c('.03')*tau
   z=c('.25')+ze
   F=f-c('.515')*(s*z+B)
   phi=(s if r<720 else 4*(c('.90')-s)) if r<900 else Tc.zero
   d0=x*z-b*y
   if r<700:score+=L*long*2*F**2
   else:
    w=c('.002')+c('.258')*(c('.94')-s)
    score+=L*long*(4*w*F-2*w*w+B*(c('.025')+c('.11')*B)**2)
    if row<=1:score-=L*long*c('.00145')*d0
   A=[score]
   for v0 in (c('.68'),c(1)):
    R0=v0*ze;f1=df+c('.515')*s*R0
    i1=d*(2*h*dh+L*s*(pH-P-c('.12')*s-c('.22')*phi*v0))+L*(2*df*((q-1)*f+B*c('.4827'))-s**3*R0*(c('1.75')+c('.65')*tau)*b*d0+4*f1*F)
    i2=L*((q-1)*df**2+2*f1**2-c('.28')*d*q-3*s**3*R0**2*(1-tau)*b*d0)
    A.extend((long*i1,long*i2))
   cuts=[[lx,ux],[0,1],[R('.50'),R('.98614')],[c(r,1000),c(t,1000)]]
   out=probe(A,cuts)
   print(row,r,int(out[0]),out[1],flush=True);assert out[0]>0

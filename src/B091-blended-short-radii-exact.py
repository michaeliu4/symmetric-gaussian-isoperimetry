# B091a: small-angle (.10), medium pressure, short radii; exact coefficients.
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import comb
from functools import lru_cache
R,t,u=ring('t,u',QQ)
n=lambda x: QQ(str(x))
from math import lcm
from fractions import Fraction
def axis_rows(rows,D,l,h):
 den=lcm(l.denominator,h.denominator)
 L=int(l*den);W=int((h-l)*den); P=[L**j for j in range(D+1)];V=[den**j for j in range(D+1)]; Q=[W**j for j in range(D+1)]
 C=[comb(D,i) for i in range(D+1)]; C0=lcm(*C)
 result=[]
 for row in rows:
  K=[row[i]*V[D-i] for i in range(D+1)]
  co=[Q[j]*sum(K[i]*comb(i,j)*P[i-j] for i in range(j,D+1)) for j in range(D+1)]
  result.append([sum(co[i]*comb(k,i)*(C0//C[i]) for i in range(k+1)) for k in range(D+1)])
 return result,den**D*C0
def minima(F,T,U=(0,0)):
 if U[0]==U[1]: F=F.compose(u,n(U[0]))
 m,k=F.degrees()
 common=lcm(*(int(c.denominator) for c in F.values()))
 rows=[[0]*(m+1) for _ in range(k+1)]
 for (i,j),c in F.items():rows[j][i]=int(c*common)
 rows,d1=axis_rows(rows,m,Fraction(str(T[0])),Fraction(str(T[1])))
 if k:
  rows,d2=axis_rows(zip(*rows),k,Fraction(str(U[0])),Fraction(str(U[1])))
 else:d2=1
 return Fraction(min(map(min,rows)),common*d1*d2)
a=n(.905);e=n(.49);c=n(.22);jj=n(.57);L=n(1.0015);d0=L**10-1
p1=n(1.06)*(n(.75)*a)**2/n(1.7);p2=(jj*jj+n(.0065))/n(1.8);p3=(jj*jj-c*c)/n(1.8)
q1=n(.516)*n(.93);q2=n(.00516);q3=n(.21414)
def left():
 s=t;q=s*s;y=s-1
 h=n(1.28)-n(.14)*s-n(.235)*q;hl=n(1.28)-n(.25)*s
 F=n(.27)+n(.22)*s;j=hl-h;N=n(.45)*s;U=F-q1*s-q2;V=N+q3*s
 p0=q*(n(.083)+n(.043)*s+n(.054975)*q)
 for l,r,neg in [(0,QQ(22,47),True),(QQ(22,47),.75,False),(.75,1,False)]:
  T=(q-1)*(2*h*j*(n(1.018) if neg else 1)+n(.5249)*q-p0)+n(.01)*s*((0 if neg else n(2.036)*h*j)+n(.5439)*q-p0)
  A=2*(q-1)*F*N-T-n(.00431)*s**3+4*U*V
  B=(q-1)*N*N-n(1.018)*j*j*n(.01)*s+2*V*V
  cut=(l,r)
  vals=[minima(v,cut) for v in (U,A,B)]
  assert vals[0]>0 and min(vals[1:])>=0
  print("left",cut,*map(float,vals),flush=True)
def right(delay,loc):
 s=t**20;y=s-1;q=s*s
 F=e+c*y if delay else e+jj*y-(jj-c)*d0
 H=a; DH=t**15; DP=t**30
 J=(n(1.28)-n(.25)*s)*DH-H
 N=n(.27)+n(.67)*s-F;U=F-q1*s-q2;V=N+q3*s
 pbar=DP*((1-a*a)*t**4+p2*(q-t**4)-p3*t**4*((t**36 if delay else L**18)-1))-p1+p1*t**34
 u1=u if loc else n(.01);delta=q-1+u1*s
 A=DP*(2*(q-1)*F*N-s**3*(n(.92628)*u- n(49.8)*u*u if loc else n(.00431))+4*U*V)-delta*(n(2.036)*H*J+DP*(n(.5289)*q+n(.015))-pbar)
 B=DP*((q-1)*N*N+2*V*V)-n(1.018)*J*J*delta
 if loc:
  C=2*U*U+delta*(n(.0101)*u+n(.080)*y)-(0 if delay else n(.35)*u*s*(n(.98)+n(.79)*y)*(y-d0))
  Fpol=4*B*C*DP-A*A
  Rad=DP*(4+(q-1)*(F*F-e*e-n(.103)*y)-n(.02)*y**4)-(q-1)*(H*H+pbar)
  RadS=(1+q)*Rad*Rad-32*DP*DP
  if delay:RadS, rem=RadS.div((t-1)**2);assert rem==0
  cuts=[1,1.0003,1.0006,1.000750] if delay else [1.000749,1.00085,1.001,1.00125,1.0015,1.002,1.003,1.004,1.005233]
  for l,r in zip(cuts,cuts[1:]):
   circ=[minima(X,(l,r),(0,.01)) for X in (B,Fpol)]+[minima(X,(l,r)) for X in (Rad,RadS)]
   print("right near",delay,l,r,*map(float,circ),flush=True)
   assert min(circ)>=0
 else:
  cases=[(1.00523,1.009158,n(2.85)),(1.009157,1.016967,n(2.55)),(1.016965,1.026887,n(2.5)+3*(s-n(1.4)))]
  for l,r,aux in cases:
   # subdivide each for the narrow edge margins.
   for k in range(5):
    al=n(l)+(n(r)-n(l))*k/5;au=n(l)+(n(r)-n(l))*(k+1)/5
    vals=[minima(X,(al,au)) for X in (U,8*B-DP*aux*aux,A+DP*aux*U)]
    print("right outer",float(al),float(au),*map(float,vals),flush=True)
    assert min(vals)>0
left();right(True,True);right(False,True);right(False,False)

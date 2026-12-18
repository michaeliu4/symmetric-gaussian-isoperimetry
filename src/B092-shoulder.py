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
 for l,r,neg,near in [(0,QQ(22,47),True,False),(QQ(22,47),.75,False,False),(.75,.985,False,False),(.985,1,False,True)]:
  T=(q-1)*(2*h*j*(n(1.016) if neg else 1)+n(.53474)*q-p0)+n(.015)*s*((0 if neg else n(2.032)*h*j)+n(.5419)*q-p0)
  A=2*(q-1)*F*N-T-n(.008915)*s**3+4*U*V
  B=(q-1)*N*N-n(1.016)*j*j*n(.015)*s+2*V*V
  vals=[minima(v,(l,r)) for v in (U,8*B*U*U-A*A if near else A,B)]
  assert vals[0]>0 and min(vals[1:])>=0
  print("left",l,r,*map(float,vals),flush=True)
def right():
 s=t**20;y=s-1;q=s*s
 F=e+jj*y-(jj-c)*d0
 H=a; DH=t**15; DP=t**30
 J=(n(1.28)-n(.25)*s)*DH-H
 N=n(.27)+n(.67)*s-F;U=F-q1*s-q2;V=N+q3*s
 pbar=DP*((1-a*a)*t**4+p2*(q-t**4)-p3*t**4*(L**18-1))-p1+p1*t**34
 de=q-1+n(.015)*s
 for j0,(l,r,Z,Hm) in enumerate([(1.00957658,1.013205, n(3.05),n(1.02)),(1.0132,1.016967,n(3.0),n(1.027)),(1.016965,1.026887,n(3.02)+3*(s-n(1.4)),n(1.027))]):
  A=DP*(2*(q-1)*F*N-n(.008915)*s**3+4*U*V)-de*(2*Hm*H*J+DP*(n(.5289)*q+n(.013))-pbar)
  B=DP*((q-1)*N*N+2*V*V)-Hm*J*J*de
  for k in range(5):
   al=n(l)+(n(r)-n(l))*k/5;au=n(l)+(n(r)-n(l))*(k+1)/5
   vals=[minima(X,(al,au)) for X in (U,8*B-DP*Z*Z,A+DP*Z*U)]
   print("right",float(al),float(au),*map(float,vals),flush=True)
   assert min(vals)>0

# The missing shoulder: conditional on an independent low-trial reserve.
from itertools import product
def mid():
 s=t**20;y=s-1;q=s*s
 pbar0=(1-a*a)*t**34+p2*t**30*(q-t**4)+p1*(t**34-1)
 H=a; DH=t**15; DP=t**30
 J=(n(1.28)-n(.25)*s)*DH-H
 for b,xb,k0,k1,extra,xl,xu,delay in product([],[],[],[],[],[],[],[]):pass
 for b in [n(.065),n(.1)]:
  for xl,xu,ang in [(n(.10),n(.12),n(.04)),(n(.12),n(.15),n(.022))]:
   for left,right,kap,delay,ordered in [
    (1,1.000399,.0,True,True),
    (1.000398,1.000750,.024,True,True),
    (1.000749,1.00148,.024,False,True),
    (1.001478,1.002918,.009,False,True),
    (1.002917,1.005233,.002,False,True),
    (1.00523,1.009576583,0,False,False)]:
    X=u;ux=b*X;de=q-1+s*ux
    F=e+c*y if delay else e+jj*y-(jj-c)*d0
    N=n(.27)+n(.67)*s-F;U=F-q1*s-q2;V=N+q3*s
    pbar=pbar0-p3*t**34*((t**36 if delay else L**18)-1)
    C=2*U*U+ang*(X-n(.1))**2+n(kap)*(1+s)*(y*y+n(.996)*y*ux+n(.498)**2*(n(.2)*b-n(.01))*X*X)
    B=DP*((q-1)*N*N+2*V*V)-n(1.02)*J*J*de
    for BB in ([n(.01)] if ordered else [n(0),n(.01)]):
     A=DP*(2*(q-1)*F*N-s**3*(n(.92628)*ux-n(.996)*BB)+4*(U+n(.516)*(n(.01)-BB))*V)-de*(n(2.04)*H*J+DP*(n(.5289)*q+n(.013))-pbar)
     F0=4*B*C*DP-A*A
     def ck(I,K,depth=0):
      aa,bb,cc=[minima(v,I,K) for v in (A,B,C)]
      assert bb>0 and cc>0
      if aa>=0:return float(aa)
      sign=minima(F0,I,K)
      if sign>=0:return float(sign)
      if depth==8:raise AssertionError((float(b),float(BB),I,K,float(sign)))
      if depth%2==0:
       m=(I[0]+I[1])/2;return min(ck((I[0],m),K,depth+1),ck((m,I[1]),K,depth+1))
      m=(K[0]+K[1])/2;return min(ck(I,(K[0],m),depth+1),ck(I,(m,K[1]),depth+1))
     result=ck((n(left),n(right)),(xl,xu))
     print("mid",float(b),float(xl),float(BB),left,right,kap,result,flush=True)
mid()

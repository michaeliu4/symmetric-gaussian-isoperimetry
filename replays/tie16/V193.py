# V193 n=19; signed support proof with taper L^5
from fractions import Fraction as R
from math import isqrt
def q(x): return R(str(x))
def sqrup(x): return R(1+isqrt(int(x*10**24)),10**12)
def check(a,b,p,t,m,B,U,V):
 # [a,b] for L, [p,t] for support, [m,B] for b_pressure/a_support
 emx=min(q(.05892),q(.25342)**2/m**2)
 Emax=min(q(.122),(18+m)*q(.25342)**2/m**2-1)
 D=1+Emax+b-p*p
 if D<0:return 1,1
 D0=max(0,(18+B)*q(.25083)**2/B**2-1)+1+a-t*t
 D0=max(0,D0)
 s=q(.88)
 rl=1+min(m*a,B*a)/4;ru=1+max(m*b,B*b)/4
 h0=1/t**2-t/rl**3;h1=1/p**2-p/ru**3
 z0=max(0,p/ru**2-1/p,1/t-t/rl**2)/2
 v=s-1/rl**2;w=s-1/ru**2;R0=max(-v,w)
 aa=max(0,a);bb=max(0,b)
 T=min(a-aa**5,b-bb**5)
 J=min(b-aa**5,q(.535))
 d=q(.01606)/(q(.2533)+q(.052)/t-q(.06424))
 c=(B*(1-U))**2/(4*max(q(.077),q(.17)-D*t**4/(4*rl**6)))
 K=s*(1-V)
 A=q(1.15)+2*(1-U)*min(v*p*p,v*t*t)-4*c*(R0*t*t/m)**2-d*K*K*t**6*q(2.33)**2
 P=t*t*(q(2.56)*U*R0+q(1.301)*B*s*V)
 l0=m*(q(.15)+U)+4*c*min(v*p*p/B,v*t*t/m)+2*d*K*p**4
 l1=B*(q(.15)+U)+4*c*max(w*t*t/m,w*p*p/B)+2*d*K*t**4
 C0=p/ru**3-K*t**3+(1-U)*v
 C1=t/rl**3-K*p**3+(1-U)*w
 c0=min(m*C0,B*C0)+q(.68)*min(T*p**3,T*t**3)+min(h0*l0,h0*l1,h1*l0,h1*l1)
 c1=max(m*C1,B*C1)+q(.68)*max(J*p**3,J*t**3)+max(h0*l0,h0*l1,h1*l0,h1*l1)
 h=max(-h0,h1)
 cost=U*min(h0*m*m/t**2,h0*B*B/p**2)/2-h*h*(c+d*t*t*q(2.56)**2+q(.2125)*B*B)
 L0=a-2*(t-1);L1=b-2*(p-1)
 Y=min(T*L0,T*L1,J*L0,J*L1)
 F=2/emx-B/p
 j=10+B*Emax/p
 v=max(aa,min(bb,j/F))
 Q=F*v*v-2*j*v-20*(1+Emax-p*p)
 E=q(.85)*F*z0*z0+min(D*cost,D0*cost)+q(.17)*min(m*p*Y,B*t*Y)
 E+=q(.17)*min(p*p*aa**4*Q,t*t*bb**4*Q)-q(.017)*max(a*a,b*b)-q(1.28)*B*U*h*sqrup(D)
 return A,4*A*E-(P+max(-c0,c1)*sqrup(D))**2
def run(a,b,p,t,m,B,U,V,dep=0):
 A,J=check(a,b,p,t,m,B,U,V)
 if A>q(.0001) and J>q(.0001):return 1,dep,A,J
 assert dep<26, [float(x) for x in (a,b,p,t,m,B,U,V,A,J)]
 if (b-a)>2*(t-p):
  i=(a+b)/2; lhs=(a,i,p,t);rhs=(i,b,p,t)
 else:
  i=(p+t)/2;lhs=(a,b,p,i);rhs=(a,b,i,t)
 y,z=[run(*box,m,B,U,V,dep+1) for box in (lhs,rhs)]
 return y[0]+z[0],max(y[1],z[1]),min(y[2],z[2]),min(y[3],z[3])
rows=[(-1.034,1,.30,.74,1,0),(-1.034,1,.74,.82,.62,0),(.38,1,.82,.978,.56,0),(.38,1,.978,1.015,.45,0),(.50,1,1.015,1.105,.20,0),(.50,1,1.105,1.175,.325,0),(.50,1,1.175,1.225,.41,.090),(.50,1,1.225,1.265,.425,.20),(.50,1,1.265,1.31,.50,.32),(.50,1,1.31,1.457,.70,.55)]
for row in rows:
 a,b,p,t,u,v=row
 for m,B in [(1.033,1.045),(1.045,1.06),(1.06,1.108)]:
  n,l,A,J=run(*map(q,[a,b,p,t,m,B,u,v]));print(p,m,n,l,float(A),float(J))


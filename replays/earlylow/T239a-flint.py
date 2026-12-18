# Rational check for the high-support normal projection of T239a; no dependencies.
from fractions import Fraction as _Fraction
from flint import fmpq as _fmpq
def Q(x=0,y=None):
 if y is not None:return _fmpq(x,y)
 if isinstance(x,_fmpq):return x
 z=_Fraction(x)
 return _fmpq(z.numerator,z.denominator)

from functools import lru_cache
@lru_cache(None)
def f(x):return Q(str(x))
def mul(a,b,c,d): return min(a*c,a*d,b*c,b*d), max(a*c,a*d,b*c,b*d)
def sq(x,y):return max(-x,y)**2
def bound(l,h,p,t,b,B):
 # L in [l,h], p in [p,t], ratio in [b,B]
 eps=min(f(.11083),(f(.341)/b)**2)
 d0=min(f(.235),(11+b)*(f(.341)/b)**2-1,f(17.5)*max(f(.3329)-f(.34097613)/B,f(.3159)-f(.32284333)/B))
 D=1+d0+h-p*p
 if D<=0:return (1,1,1)
 R=f(.17); i=f(2.223)
 P=(p+t)/2;L=(l+h)/2
 if L<=f(.68):
  mu=f(.76)+2*(P-f(1.18))+f(.6)*(b-f(1.06))
  ss=max(f(0),f(.04)+f(1.3)*(P-f(1.18))-f(.2)*(L-f(.4)))
  d=f(.30)+f(1.2)*(P-f(1.18))+max(f(0),L-f(.55))
 else:
  mu=min(f(.83),f(1.6)-f(.83)*L)
  ss=max(f(0),P-f(1.205))
  d=max(f(.24),min(f(.44),f(.835)-L/2))+f(.65)*ss
 r=1+b*l/4;u=1+B*h/4
 x=max(f(0),r-t);X=max(f(0),u-p)
 g=b/(2*t*t);G=B/(2*p*p)
 c=b/(2*t);C=B/(2*p)
 F=2/eps-B/p
 tau=f(.39108)/eps+b/t
 w,W=mul(f(.90)-1/r**2,f(.90)-1/u**2,p*p,t*t);w-=R;W-=R
 y=1-t**3/r**3;Y=1-p**3/u**3
 z0=max(f(0),p/u**2-1/p,1/t-t/r**2)/2
 ps,PS=mul(y,Y,g,G)
 eta=f(1.6)**-3
 J=min(l-eta*l**4,h-eta*h**4);J1=min(h-eta*l**4,f(.757))
 j=8+B*d0/p
 v=max(l,min(h,j/F))
 Q0=F*v*v-2*j*v-16*(1+d0-p*p)
 EE=f(.85)*F*z0*z0-f(.021)*h*h+f(.85)*(l/eps-B*(t-1))*x*x
 EE+=f(.16)*min(J*b*p*(l-2*(t-1)),J1*B*t*(l-2*(t-1)))+f(.16)*eta*min(p*p*l**3*Q0,t*t*h**3*Q0)
 H=max(R+f(.5)*max(f(0),L-f(.80)),(w+W)**2/f(.83))
 aUA=f(1.32)-sq(w,W)/H
 # A and E square completion. X terms always multiplied by |X|²=actual D.
 alpha,beta=mul(R+y,R+Y,g/H,G/H)
 c0=b*(1/t**2+f(.90)-1/r**2)+f(.64)*p**3*J+f(.30)*ps+f(1.70)*x*p*p-2*(mu+ss)-2*mul(w,W,g-beta,G-alpha)[1]
 c1=B*(1/p**2+f(.90)-1/u**2)+f(.64)*t**3*J1+f(.30)*PS+f(1.70)*X*t*t-2*(mu+ss)-2*mul(w,W,g-beta,G-alpha)[0]
 # base coefficient of D
 e0=mul(R+2*y,R+2*Y,g*g,G*G)[0]-H*sq(alpha,beta)-f(.85)*sq(ps,PS)
 ee=EE-(H-R)*f(1.05)**2+min(f(0),D*e0)
 def inv(H):
  a=tau-D*C*C/H; e=d-D*ss*ss/H; b0=mu+D*c*ss/H; b1=mu+D*C*ss/H
  assert a>0
  return a,b0/a,b1/a,e-b1*b1/a
 def proj(inv,u,U,v,V):
  a,l,h,z=inv;t,T=mul(u,U,l,h)
  return u,U,v-T,V-t
 def norm(inv,p):
  u,U,v,V=p;a,l,h,z=inv
  return sq(u,U)/a+sq(v,V)/z
 def cross(inv,p,t):
  u,U,v,V=p; x,X,y,Y=t; a,l,h,z=inv
  lo,hi=mul(u,U,x,X); oo,pp=mul(v,V,y,Y)
  return lo/a+oo/z,hi/a+pp/z
 T=inv(R);N=inv(H)
 if min(T[-1],N[-1])<=0:return (-1,-1,-1)
 k,K=mul(-B/2,-b/2,y,Y)
 tw=proj(T,k,K,p*ss-i*d/2,t*ss-i*d/2)
 tx=proj(T,*mul(k,K,g,G),ss*c,ss*C)
 nw=proj(N,*mul(c,C,y-1-W/H,Y-1-w/H),ss*w/H,ss*W/H)
 dl=max(f(0),1+l-t*t)
 # actual D in [dl,D]
 if dl>D:return (1,1,1)
 r1,R1=mul(y-1,Y-1,g,G)
 dx,DX=mul(c,C,r1+alpha,R1+beta)
 oz,OZ=mul(ss*dl,ss*D,alpha,beta)
 nx=proj(N,*mul(dl,D,dx,DX),mu/t-B*f(.45)*t*t-OZ,mu/p-b*f(.45)*p*p-oz)
 A=aUA-norm(T,tw)-D*norm(N,nw)
 E=ee-D*norm(T,tx)-norm(N,nx)
 x,X=cross(T,tw,tx);z,Z=cross(N,nw,nx)
 c0-=2*(X+Z);c1-=2*(x+z)
 lift=max(f(0),(c0+c1)/2-2*G*A)
 E-=lift*G*D
 return A,E,4*A*E-D*sq(c0-lift,c1-lift)
def go(l,h,p,t,b,B,n=0):
 a,e,g=bound(l,h,p,t,b,B)
 assert all(not isinstance(z,float) for z in (a,e,g))
 if min(a,e,g)>0:return 1,n,a,e,g
 assert n<30,[float(x) for x in (l,h,p,t,b,B,a,e,g)]
 x=h-l;y=2*(t-p);z=3*(B-b)
 if x>=max(y,z):
  m=(l+h)/2;s=(l,m,p,t,b,B);w=(m,h,p,t,b,B)
 elif y>=z:
  m=(p+t)/2;s=(l,h,p,m,b,B);w=(l,h,m,t,b,B)
 else:
  m=(b+B)/2;s=(l,h,p,t,b,m);w=(l,h,p,t,m,B)
 A=go(*s,n+1);H=go(*w,n+1)
 return A[0]+H[0],max(A[1],H[1]),*[min(t,u) for t,u in zip(A[2:],H[2:])]
def run():
 for Lp,U in [(.25,.50),(.50,.75),(.75,1),(1,1.25),(1.25,1.60)]:
  r=go(*map(f,(Lp,U,1.18,1.35,1.022,1.191)));print(r[0],r[1],*[float(x) for x in r[2:]],flush=True)
run()

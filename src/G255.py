
import sympy as S
from math import comb
p=lambda a:S.Rational(str(a))
b,B,L,z=S.symbols('b B L z')
P=p(.262); l=p(.2591); M=p(1.04); z0=p(.947);d0=p(.975)
q0=p(4.9)*P**2/(2*(2-p(1.25)*P))
om=P*(p(.732)+p(.075)*p(1.9))/p(4.9)
def poltest(poly,var,iv):
 A=S.Poly(poly,*var);ar=dict(A.terms());deg=A.degree_list()
 for i,(n,(lo,hi)) in enumerate(zip(deg,iv)):
  # normalized Bernstein coefficients of t^j
  T=[[sum(comb(j,h)*lo**(j-h)*(hi-lo)**h*S.Rational(comb(k,h),comb(n,h)) for h in range(min(j,k)+1)) for k in range(n+1)] for j in range(n+1)]
  nr={}
  for po,v in ar.items():
   for k,t in enumerate(T[po[i]]):
    u=(*po[:i],k,*po[i+1:]);nr[u]=nr.get(u,0)+t*v
  ar=nr
 return min(ar.values())
def aver(h,band):
 a,v=S.symbols('a v');B=a*b;L=p(.433)*(p(.2581)-a)*v
 C,A,J,I,D,F,E=h; a0,a1,mu1,target=band;M1=28*a*a if a1==p(.213) else p(1.27)
 Q=1-B-L;v0=1-z0-B;c=d0+M*v0;de=1-B/2
 ar=[]
 for U in [0,L/2]:
  ct=C+A*(Q-1)+J*v0-I*c+F*(v0**2+U)+E*(L+(Q-1)*v0)
  al=I+D*(M*de*(1+U)-2*(c+M*U))
  for mu in [p(.145),mu1]:
   ga=2*om+b*mu
   H=p(4.9)*b*b*(M1-1+B-L)/36+(q0+om)*L+(om+b*mu)**2*(L-2*U)/4
   K=D*M*(4*de*Q-2*H-de*(1+U)*ga*ga/4)
   hs=ct+D*(Q+c*c+M*M*U-M*de*(1+U)*ga/4)-al*ga/4-target
   box=[(l,P),(a0,a1),(0,1)]
   ar.append(poltest(-al*K-hs**2,[b,a,v],box))
 print('aver',*[float(t) for t in ar])
 assert min(ar)>0
def cover(h):
 C,A,J,I,D,F,E=h;b0=(z-p(.25))/p(.71); r=b0**2*(1+(p(.18)+p(.4)*b0+p(.3)*b0**4)*(1-b0))
 lo=[(p(.39),p(.22)-p(.12)/p(.70)),(p(.27),p(.22)),(p(.27)-p(.35)*p(1.015),p(.57)),(p(.27)-p(.35)*p(1.015)-p(.08)*p(1.18),p(.65))]
 hi=[(p(.39),p(.67)),(p(.39)-p(.065)*p(1.18),p(.735))]
 def pos(t,a,c,deep=0):
  v=poltest(t,[z],[(a,c)])
  if v>0:return float(v),deep
  assert deep<18,(float(a),float(c),float(v))
  mid=(a+c)/2; P=pos(t,a,mid,deep+1);Q=pos(t,mid,c,deep+1)
  return min(P[0],Q[0]),max(P[1],Q[1])
 ar=[]
 for a,c,R in [(0,p(.25),0),(p(.25),p(.96),r),(p(.96),p(1.18),1)]:
  for u,j in (lo[:1] if R==0 else lo):
   for v,k in (hi[:1] if R==1 else hi):
    g=M*z0-d0;t=1-M*z
    a0=C-A-J*z0+I*g+D*g**2+F*z0**2+E*z0-R*u-(1-R)*v
    a1=J*z+I*t+2*D*g*t-2*F*z0*z-E*z-R*j-(1-R)*k
    a2=A+D*t*t+F*z*z-E*z0; a3=E*z
    neg=a2**2*(4*a2*a0-a1**2)+a3*(4*a1**3-18*a2*a1*a0+27*a3*a0**2)
    ar += [pos(a0,a,c),pos(neg,a,c)]
 print('cover',min(t[0] for t in ar),max(t[1] for t in ar))
 assert A>E*z0 and F>=0 and D>0 and E>=0

h=list(map(p,[.516675,.356956,-.379478,.022873,4.25501,0,.168046]))
cover(h)
for lo,hi in [(.184,.213),(.213,.239)]:aver(h,list(map(p,[lo,hi,.371,.50825])))
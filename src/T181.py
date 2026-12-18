from fractions import Fraction as F
def q(x):return x if isinstance(x,F) else F(str(x))
class R:
 def __init__(s,l,h=None):
  s.l=q(l);s.h=q(h) if h is not None else s.l
  assert s.l<=s.h
 def __add__(s,t):
  t=i(t);return R(s.l+t.l,s.h+t.h)
 __radd__=__add__
 def __neg__(s):return R(-s.h,-s.l)
 def __sub__(s,t):return s+(-i(t))
 def __rsub__(s,t):return i(t)+(-s)
 def __mul__(s,t):
  t=i(t);u=[a*b for a in (s.l,s.h) for b in (t.l,t.h)]
  return R(min(u),max(u))
 __rmul__=__mul__
 def __truediv__(s,t):
  t=i(t);assert t.l>0
  return s*R(1/t.h,1/t.l)
 def __rtruediv__(s,t):return i(t)/s
 def __pow__(s,k):
  assert k>=0
  t=R(1)
  for j in range(k):t=t*s
  return t
 def __repr__(s):return '[%.11f,%.11f]'%(float(s.l),float(s.h))
def i(s):return s if isinstance(s,R) else R(s)
def power(s,m,n):
 assert s.l==s.h
 u=s.l**m
 a,b,D=0,2*10**12,10**12
 while b>a+1:
  h=(a+b)//2
  if h**n<=u*D**n:a=h
  else:b=h
 assert a**n<=u*D**n<=b**n
 return R(F(a,D),F(b,D))

s=R(1.016);b=R(.22052,.22054);t=R(.556);w=1-t*t;n=53
o=power(w/n,1,2);x=t**3+n*o**3
u=power(R(1)/20,1,2);v=(x-.25)/.13
tau=v*(1.35-.35*v);tp=(1.35-.70*v)/.13
z0=.93+.03*tau;z=z0-.000001
a=z/(t+n*o);M=54*a*a
xi=R(.58);l=(a-z*t)*xi;d=t*(t-x)*xi
vi=t+w*xi;vo=o*(1-t*xi);K=vi**2+3*n*vo**2-1
bt=(z-.25)/(z0-.25);db=(l-.09*tp*bt*d)/(z0-.25)
g=.18+.4*bt+.30*bt**4
r=bt**2*(1+g*(1-bt))
dr=(2*bt*(1+g*(1-bt))+bt**2*((.40+1.20*bt**3)*(1-bt)-g))*db
eta=.2*r*(1-r)*(1-.4*r**5)
de=.2*(1-2*r-.4*r**5*(6-7*r))*dr
tf=z0-z;dtf=.09*tp*d-l
mf=1.75+3*tf;cf=mf+tau*(2.4-mf)
Ff=-tf*cf;dF=-dtf*cf-tf*(3*tp*d*(2.4-mf)+3*dtf*(1-tau))
sL=.89*power(s,-7,10);hL=-.7*sL/s
sH=1.28-.35*s*(1-.125*s);hH=-.35*(1-.25*s)
fL=.27+.22*s+.35*(s-1.015);fH=.39+.67*s
f=.67+r*(R(.57)-.67)+dr*(fL-fH)/s
h=hH+r*(hL-hH)+dr*(sL-sH)/s
cp=R(1.06)*R(.623)**2/1.58
v0=(R(.57)**2+.0065)/1.82
Y=v0+(R(.2079)+cp-v0-.2765*(power(R(1.015),91,50)-1)/1.82)*power(s,-91,50)-cp*power(s,-17,5)
D0=1.06*hL**2+R(.57)**2+.0065-.82*Y
PH=R(.67)**2+.35*R(.35)*(1-.125*s);dPH=.67*R(.67)+.35*R(.35)*(1-.25*s)
gt=R(.33)*R(.73)**2*((t-.18)/.55)**3
nu=.984+.80*(s-1)
G=nu*(-t*gt*K+3*gt*(vi-t)**2/(t-.18)+2*gt*n*vo**2/(t-o))+.80*s*gt*(vi-t)
assert R(.25).l<x.l<x.h<R(.251).l and o.h<R(.18).l
print('t,o,x,a,M,y,z',t,o,x,a,M,a/b,z,'l,d,K',l,d,K)
B=b*a;v=b*u
C=1.26415*v-.2156*B+.00935*B**2+.0539*v*B+.88006875*v**2-.001375*B**3+.007425*v*B**2+.013475*v**2*B+.10774688*v**3
Dlo=-(1+v+.51*v*v)*(C+.00000151-(.125-.194*b*b)*u*u)
Dhi=-(1+v+.50*v*v)*(C-.00000151-(.125+.002*b*b)*u*u)
for dt in [R(Dlo.l,Dhi.h)]:
 D=dt+.08*u-.020-.035*(x-.25)
 PL=Y+D/(s*s);dPL=D0-(D+.105*d)/(s*s)
 P=r*PL+(1-r)*PH-eta/s
 dP=r*dPL+(1-r)*dPH+dr*(PL-PH)-de/s
 raw=dP+dF*l-f*f-h*h/(1-b*s*t)+(P-z*Ff-.035)*K+G
 print('D',D,'raw',raw,'P/s, dP, F, dF, f, h, G',P,dP,Ff,dF,f,h,G)
 for p in [.5,1.2]:
  amp=.018+.5*(x-.23)+R(.006)
  c=amp*(1.14-s)/.14-p*tf
  dc=(1.5*d*(1.14-s)/.14-p*dtf)/s-amp/.14
  q2=s*s;del0=q2+b*s*x-1;ex=z*x-a
  delta=c*(-((q2-1)*z+a*b*s)*K+2*b*s*ex+2*(q2+b*s*x)*l+3*b*s*d*(z+l))+dc*(b*q2*ex+s*del0*l)
  print('p,c,dc,delta,total',p,c,dc,delta,raw+delta)
  assert c.l>0 and (raw+delta).h<0

  e=.085*tf
  assert 0<e.l and e.h<min(w.l for w in [.09*(x-.25),.22*(.38-x)**2,.014*(.12-tf),.020*(1.10-s),.034*(s-.98)])
  de0=.085*dtf/s
  H=sH+r*(sL-sH)
  gn=s*(1-b*s*x)
  deltaP=(2*H-e)*e/gn
  gain=(deltaP*K/s+(2*e*h+2*(H-e)*de0-deltaP*(1-2*b*s*x-3*b*s*d))/gn+(2*h*de0-de0**2)/(1-b*s*t))
  print('e,edot,deltaP,gain,after',e,de0,deltaP,gain,raw+delta+gain)
  assert (raw+delta+gain).l>0

"""Exact small scalar endpoint calculations for B142, not geometric search."""
from fractions import Fraction as F
from math import isqrt, factorial
q=F
S=10**16
def sl(v):return q(isqrt(v.numerator*S*S//v.denominator),S)
def su(v):return sl(v)+q(1,S)
def exp_lower(v):
 assert 0<=v<=q('.5')
 return sum((-v)**j/factorial(j) for j in range(12))
pi0=q('3.14159265');pi1=q('3.14159266')
def poly(a,b=0,c=0):return (q(a),q(b),q(c))
def add(X,Y):return tuple(x+y for x,y in zip(X,Y))
def times(X,t):return tuple(x*t for x in X)
def val(X,x):a,b,c=X;return a+b*x+c*x*x
def mn(X):a,b,c=X;return min(a,a+b+c,val(X,-b/(2*c)) if c>0 and 0<-b<2*c else a)
def mx(X):return -mn(times(X,-1))
def Ps(qs):return tuple(map(q,qs.split()))
# b0,p,l,lambda,mu,Lmax,V,t0,t1,c,y+,D+,delta0,h_offset,f*,beta,half_cc, j+, CA0, CAtrace
rows=[
'.20046 .20180 1.2091 1.123 .316 .557 3.86 .395 .376 2.67 .6506 .2276 .3272 .024 .11196 .15318 .096 2.324 .603 .124',
'.20412 .208 1.218 1.129 .327 .557 4.08 .394 .372 2.80 .6350 .2130 .3254 .026 .11130 .15150 .097 2.38 .620 .125',
'.20850 .22 1.233 1.14 .35 .557 4.12 .390 .365 2.96 .6155 .1910 .3403 .027 .10983 .14830 .099 2.45 .635 .125',
'.22 .235 1.385 1.213 .415 .740 0 .383 .345 2.90 .57620 .1695 .3733 .029 .10831 .14441 .101 0 0 0']
for id,rs in enumerate(rows,1):
 b0,p,l,la,mu,L,V,t0,t1,c,y,D,d,h,fs,beta,half,j,CA0,CAt=Ps(rs)
 B=(2+p*p*L)/73
 a=(2/b0+b0*L)/73
 X=B+p*p*L
 Q=1-X
 m=sl(Q-p*p*(q('.609') if V else q('.926')))
 assert la*la>=l/(1-p*p)
 assert mu*mu>p*p*(q('2.32') if V else q('2.823'))/(Q if V else q('.911'))
 if V:
  assert l>=1/((1-p**4)*(1-q('.85')*p))
  ca2=1+q('1.82')*p*p
  assert CA0**2>ca2-(1-p*p/(4*m*m))**2/min(q('1.394')+a*a,72*a*a)
  assert CAt>1/sl(72*(1-B))+p*su(q('2.32'))/72
  # Round the slope upward.
  U=mu/sl(1-p*p)
  assert sl(j)-U>0
  assert mn(add(poly(sl(j)**2,-2*sl(j)*U,U*U),
    times(poly(q('1.611')+p*l,p*la,-q('1.611')),-2/(2-q('1.25')*p))))>0
  JB=1+j+B*V
  A=JB+ca2*l+2*CA0*su(l*JB)+2*CAt*(p*l+su(j*l))
  assert A<2*V, ('variance',id,float(A),float(2*V))
  assert B*(1+CA0*su(l/JB))<2
 H=poly(l,la)
 Z=poly(q('2.198')+p*l,p*la,-q('2.198'))
 C=times(add(poly(1-B*l-p*p*l/(t0*(2-q('1.25')*p)), -p*mu*la),times(Z,-t0/2)),q('6.4')*t0)
 C=add(C,poly(b0*b0*l))
 f=mn(C)
 assert f>0
 # l' slopes before replacing with l: §1 negative; §5 positive.
 assert -q('6.4')*t0*B-q('6.4')*t0*t0*p/2-q('6.4')*p*p/(2-q('1.25')*p)+b0*b0<0
 assert t1*p/2 +p*p/(4*t1*(2-q('1.25')*p))-b0*b0/(q('6.4')*t1)>0
 if V:
  g=1/(2+B+p*p*L)
  K=1+B*((2*c-2)*l+2*c*V)-b0*b0*g*(V-l)
  c1=(c-1)**2*(1-b0*b0/2)/(c*c*g-K/f)
  assert c*c*g>K/f
  assert 71*b0*b0*y*y-1+b0*b0/2>c1*(y-g)
  assert 142*b0*b0*y>c1 and D>c1*(y-g)
 else:
  assert y>(2/b0**2+L)/73
  assert D>(2*y-1)*(1-b0*b0/2)+B*L
  m=q('.923')
 x=q('.9778') if id==1 else 1-q('.913')*p*p
 assert d<=x-y
 vmax=(su(l)+1/sl(1-p*p))**2/2
 T=D/f
 assert y*((B+p*p*(l+vmax)*T)/(1+m)+p*p*l*T/(1+sl(1-B)))<h,('h',id)
 # First two tilt moments: q=1 and q>=2, respectively.
 def drift(R):
  return p*(su(q(1)/R)+a*2/R)+a*(su(q(24)/R**3)+a*6/R**2)
 assert drift(2)/2<q('.23') and drift(3)<q('.5')
 assert q('.138')+q('.252')*a<q('.173')
 # Exact Jensen bounds from (A.6), allowing p=.235; monotonic in a.
 fl=exp_lower(q('1.33')*p-q('3.323')*a/(3*(1+q('.75')*a*6/q('3.323'))))/(6*(1+q('.75')*a*q('1.33'))**2)
 be=sl(pi0)/8*exp_lower(2*p/sl(pi0))/(1+4*p/(3*sl(pi0)))
 cp=15*sl(pi0)/144*exp_lower(q('1.806')*p)/(1+q('.75')*q('1.806')*p)**4
 cn=3*su(pi1)/(16*q('1.14')**2*sl(q('1.14')))
 assert fl>fs and be>beta and (cn-cp)/2<half
 # To be safe use .173 in the upper tangent tilt account.
 hprice=q('.173')
 P=add(times(Z,t1/2),poly(p*p*l/(4*t1*(2-q('1.25')*p))-b0*b0*l/(q('6.4')*t1),p*mu*la/2))
 Cm=mx(P)
 assert d*(1-p*p)> max(T*q('.23')+(1-q('.23'))/(1-B)*(D/(q('6.4')*t1)+Cm*T),
    (D/(q('6.4')*t1)+Cm*T)/(1-B))
 assert beta-half>0 and p*q('.183')>fs*b0*b0/2
 for nu in [q(0),q('.23')]:
  constant=d*((1-p*p)*fs+b0*(beta-half*d))-fs*(1-nu)*D/((1-B)*q('6.4')*t1)-p*hprice*h
  bracket=add(times(P,fs*(1-nu)/(1-B)),
      add(times(H,p*hprice),poly(fs*nu+(p*q('.183')-fs*b0*b0/2)*l)))
  z=add(times(C,constant),times(bracket,-D))
  assert mn(z)>0, ('final',id,float(nu),float(mn(z)),[float(k) for k in z])
  print(id,float(nu),'min',float(mn(z)),'coeff',*[float(k) for k in z])

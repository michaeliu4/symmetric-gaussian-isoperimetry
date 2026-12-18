"""Rational coefficient check for B152: four geometric estimates, five scalar pressure envelopes."""
from fractions import Fraction as Q
from math import isqrt,factorial
C=10**18
import sys
N=int(sys.argv[1]) if len(sys.argv)>1 else 63
aCap=Q(".141")
def lo(x):return Q(isqrt(x.numerator*C*C//x.denominator),C)
def hi(x):return lo(x)+Q(1,C)
def expl(x):
    assert 0<=x<=Q('.5')
    return sum((-x)**j/factorial(j) for j in range(12))
def ps(s):return tuple(map(Q,s.split()))
def pp(x,y=0,z=0):return (Q(x),Q(y),Q(z))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def times(a,b):return tuple(x*b for x in a)
def val(a,r):return a[0]+r*(a[1]+r*a[2])
def mn(a):return min(a[0],sum(a),val(a,-a[1]/(2*a[2])) if a[2]>0 and 0<-a[1]<2*a[2] else a[0])
def mx(a):return -mn(times(a,-1))
pi0,pi1=ps('3.14159265 3.14159266')
# The slight extension a<=.139 in R238 leaves its only a-dependent estimate safely below .020.
v=Q('1.05')*aCap
assert v*v*Q('2.5')/(2*(1+v*Q('2.5')))<Q('.020')
def nuUpper(c,a):
 K=c*(2*a/3+Q('1.57')*a*a/9)+a*(Q('1.57')+Q('2.674')*a/3+Q('4.9')*a*a/36)
 return (Q('1.256')*c+2*K)/(4+2*K)
assert nuUpper(Q('.238'),aCap)<Q('.185')
# b0,p,c_op,x_over_b,l,lambda,mu,j+,V+,t0,t,shift,y+,D+
rows=[
 '.22 .22054 .920 .9834 1.258 1.151 .397 2.500 4.16 .387 .360 3.28 .6287 .2281',
 '.22423 .22610 .920 .9724 1.267 1.156 .397 2.527 4.16 .385 .355 3.36 .6096 .2010',
 '.23008 .23210 .956 .971 1.290 1.168 .397 2.559 4.16 .382 .350 3.40 .5847 .1650',
 '.23641 .23860 .956 .9694 1.301 1.175 .397 2.591 4.16 .379 .344 3.40 .5589 .1265',
 '.24330 .24568 .994 .9677 1.328 1.190 .397 2.640 4.16 .376 .336 3.40 .5318 .0860'
]
for i,row in enumerate(rows,1):
 b,p,c_op,xx,l,la,mu,j,V,t0,t,c,y,D=ps(row)
 B=(2+p*p*Q('.74'))/(N+1)
 a=(2/b+b*Q('.74'))/(N+1)
 m=lo(max(Q('.911'),1-B-p*p*Q('.74'))-p*p*Q('.926'))
 A=y*p
 
 assert l>1/((1-p**4)*(1-p*c_op)),('l',i,float(1/((1-p**4)*(1-p*c_op))))
 assert la**2>=l/(1-p*p)
 X=mu/lo(1-p*p);J=lo(j)
 assert J>X
 assert mn(add(pp(J*J,-2*J*X,X*X),times(pp(Q('1.611')+p*l,p*la,-Q('1.611')),-2/(2-Q('1.25')*p))))>0
 cA2=1+Q('2.323')*p*p
 cAo=hi(cA2-(1-p*p/(4*m*m))**2/(N*a*a))
 cAt=1/lo(N*(1-B))+(p*hi(Q('2.823'))-b)/N
 JB=1+j+B*V
 assert JB+cA2*l+2*cAo*hi(l*JB)+2*cAt*(p*l+hi(j*l))<2*V
 assert B*(1+cAo*hi(l/JB))<2
 H=pp(l,la)
 Z=pp(Q('2.198')+p*l,p*la,-Q('2.198'))
 Cx=times(add(pp(1-B*l-p*p*l/(t0*(2-Q('1.25')*p)),-p*mu*la),times(Z,-t0/2)),Q('6.4')*t0)
 Cx=add(Cx,pp(b*b*l)); f=mn(Cx)
 assert -Q('6.4')*t0*(B+t0*p/2)-Q('6.4')*p*p/(2-Q('1.25')*p)+b*b<0
 g=1/(2+B+p*p*Q('.74'))
 K=1+B*((2*c-2)*l+2*c*V)-b*b*g*(V-l)
 g1=c*c*g-K/f
 assert g1>0
 J=(c-1)**2*(1-b*b/2)/g1
 e=(N-1)*b*b
 y=(J+hi(J*J-4*e*(J*g-1+b*b/2)))/(2*e)+Q("0.00000001")
 D=J*(y-g)+Q("0.00000001")
 A=y*p
 assert A<aCap,('a',i,float(A))
 delta=xx-y
 h= y*((B+p*p*(l+(hi(l)+1/lo(1-p*p))**2/2)*(D/f))/(1+m)+p*p*l*(D/f)/(1+lo(1-B)))
 # Reverse pressure constants. In the last two rows the original Jensen comparison suffices.
 fs=expl(Q('1.33')*p-Q('3.323')*A/(3*(1+Q('.75')*A*6/Q('3.323'))))/(6*(1+Q('.75')*A*Q('1.33'))**2)
 f1=Q((fs*10**6)//1,10**6)
 if i<=3:
  nu0,nu1,reverse,_,half,price=ps('.108 .185 .28 .162 .061 .135')
  nu1,beta=ps(['.177 .1662','.179 .1651','.181 .1639'][i-1])
  assert nuUpper(p,aCap)<nu1
  ma,mb=ps('1.12837 1.12838')
  zz=p*mb-p*ma**3/(3*(1+Q('.75')*p*mb))-p*p*ma*ma/(2*(1+2*p*mb/3))
  assert lo(pi0)/8*expl(zz)/(1+2*p*mb/3)>beta
 else:
  nu0,nu1,reverse,half,price=ps('0 .235 1 .104 .173')
  beta=lo(pi0)/8*expl(2*p/lo(pi0))/(1+4*p/(3*lo(pi0)))
  cp=15*lo(pi0)/144*expl(Q('1.806')*p)/(1+Q('.75')*Q('1.806')*p)**4
  cn=3*hi(pi1)/(16*Q('1.14')**2*lo(Q('1.14')))
  assert (cn-cp)/2<half
  def gamma(a,R):
   r=Q(R);return p*(hi(pi1)/(4*lo(2*r))*3+a*2/r)+a*(15*hi(2*pi1)/(8*r*lo(r))+a*6/(r*r))
  assert gamma(A,2)/2<nu1 and gamma(A,3)<Q('.5')
  assert Q('.138')+Q('.252')*A<price
 Phat=add(times(Z,t/2),pp(p*p*l/(4*t*(2-Q('1.25')*p))-b*b*l/(Q('6.4')*t),p*mu*la/2))
 vmax=mx(Phat); Tmax=D/f
 assert delta*(1-reverse*p*p)>max(D/((1-B)*Q('6.4')*t)+vmax*Tmax/(1-B),
   nu1*Tmax+(1-nu1)*(D/(Q('6.4')*t)+vmax*Tmax)/(1-B))
 assert beta>half and p*Q('.183')>f1*b*b/2
 assert t*p/2+p*p/(4*t*(2-Q('1.25')*p))-b*b/(Q('6.4')*t)>0
 for v in [nu0,nu1]:
  cons=delta*((1-reverse*p*p)*f1+b*(beta-half*delta))-f1*(1-v)*D/((1-B)*Q('6.4')*t)-p*price*h
  trap=add(times(Phat,f1*(1-v)/(1-B)),add(times(H,p*price),pp(f1*v+(p*Q('.183')-f1*b*b/2)*l)))
  out=add(times(Cx,cons),times(trap,-D))
  assert mn(out)>0,('last',i,float(v),[float(q) for q in out],float(mn(out)))
  print(i,float(v),float(mn(out)), 'f1',float(f1),'L',float(l),'h',float(h),'y',float(y),'A',float(A),'D',float(D))

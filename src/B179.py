"""Exact rational checks for B179 at n=49.
Only scalar comparison of already derived geometric bounds is checked.
Five actual pressure chords, 73 contiguous L/T ranges, two slope endpoints.
From B178 with R270 and a conditional S98zzw2 price.
"""
from fractions import Fraction as Q
from math import isqrt,factorial
C=10**18
N=49
aCap=Q(".164")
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
assert aCap==Q('.164') # use R187, not the old .160 transport
def nuUpper(c,a):
 K=c*(2*a/3+Q('1.57')*a*a/9)+a*(Q('1.57')+Q('2.674')*a/3+Q('4.9')*a*a/36)
 return (Q('1.256')*c+2*K)/(4+2*K)
assert nuUpper(Q('.238'),aCap)<Q('.200')
# b0,p,c_op,x_over_b,mu,j+
rows=[
 '.22 .22054 .744 .9834 .352 2.400',
 '.22423 .22610 .744 .9724 .361 2.410',
 '.23008 .23210 .744 .971 .371 2.420',
 '.23641 .23860 .744 .9694 .382 2.434',
 '.24330 .24568 .744 .9677 .394 2.490',
]
def test(i,row,ll,lh):
 b,p,c_op,xx,mu,j=ps(row)
 ang=Q('.74')
 c,t0,t=ps('2.60 .42 .39' if i==1 else '2.74 .42 .39' if i==2 else '2.80 .40 .39')
 l=lh; la=hi(l/(1-p*p))
 Lcap=min(Q('.332676'),Q('.36')*l); ycap=Q('1'); Tcap=Q('.36'); mu0=mu
 for iteration in range(6):
  mu=mu0
  B=min((2+p*p*Lcap)/(N+1),p*p*ycap)
  a=min((2/b+b*Lcap)/(N+1),p*ycap)
  m=lo(max(Q('.9339'),1-B-p*p*Lcap)-p*p*Q('.527'))
  
  assert mu*mu*max(Q('.9339'),1-B-p*p*Lcap)>p*p*Q('2.4')
  assert la**2>=l/(1-p*p)
  X=mu/lo(1-p*p);J=lo(j)
  assert J>X
  assert mn(add(pp(J*J,-2*J*X,X*X),times(pp(Q('1.46')+p*l,p*la,-Q('1.46')),-2/(2-Q('1.25')*p))))>0
  cA2=1+Q('1.9')*p*p
  cAo=hi(cA2-(1-p*p/(4*m*m))**2/min(N*((2/b+b*Lcap)/(N+1))**2,Q('1.33')+a*a,a*((2+p*p*Lcap)/b-a)))
  cAt=(hi((1-b*b/2)*(N-1))+p*hi(Q('2.4')))/N
  V=Q('3.82' if i==5 else '3.75')
  JB=1+j+B*V
  assert JB+cA2*l+2*cAo*hi(l*JB)+2*cAt*(p*l+hi(j*l))<2*V
  assert B*(1+cAo*hi(l/JB))<2

  mu=min(mu0,(a+p*(1+p*hi(l*j)/2)*Tcap/(1-B))/(lo(1-B)*(1-p*p*Lcap/(1-B))))
  H=pp(l,la)
  Z=pp(Q('2.079')+ang*p*l,ang*p*la,-Q('2.079'))
  Cx=times(add(pp(1-B*l-p*p*l/(t0*(2-Q('1.25')*p)),-p*mu*la),times(Z,-t0/2)),Q('6.4')*t0)
  Cx=add(Cx,pp(b*b*l)); f=mn(Cx)
  assert -Q('6.4')*t0*(B+ang*t0*p/2)-Q('6.4')*p*p/(2-Q('1.25')*p)+b*b<0
  g=(1+Q('.07')*b*b)/(2+B+p*p*Lcap)
  Veff=min(V,(1+1/Q('.197'))*(1/(1-p*c_op)-(1-B*B)*ll)/((1-B)**2*(1+Q('.471')*b*b)**2))
  if i<=2 and a<Q('.177') and B<Q('.039') and c*a<=Q('.497') and Q('.48')<=g<=Q('.5'):
   # Conditional W.1/w2 calculation: its a,B,n prerequisites replaced by verified actual caps.
   Vc=(1+1/Q('.18'))/((1-B)**2*(1+Q('.471')*Q('.22')**2)**2)
   assert Vc<Q('6.79') and B+p*p*Lcap<Q('.061')
   Hc=max(Q('.400'),c*a+Q('.028'))
   assert Hc<=Q('.525')
   Wc=Vc*(1/(1-p*Hc)-ll)/(1-Q('.023')*p*Vc)
   Veff=min(Veff,Wc)
  assert Veff>=l
  K=1+B*((2*c-2)*l+2*c*Veff)-b*b*g*(Veff-l)
  g1=c*c*g-K/f
  assert g1>0
  J0=(c-1)**2/g1
  e=(N-1)*b*b+J0*b*b
  hlin=b*b-J0*(1+b*b*g)
  w0=J0*g-1
  assert e>0 and 1+b*b*g-2*b*b>0
  y=min(ycap,(-hlin+hi(hlin*hlin-4*e*w0))/(2*e)+Q("0.00000001"))
  assert g<y<=1
  D=J0*(1-b*b*y)*(y-g)+Q("0.00000001")
  A=y*p

  if f>0: Lcap=min(Lcap,Q(-((-l*D/f*10**10)//1),10**10))
  ycap=min(ycap,Q(-((-y*10**10)//1),10**10))
  Tcap=min(Tcap,Q(-((-D/f*10**10)//1),10**10))
 assert A<aCap,('a',i,float(A))
 delta=xx-y
 h= y*((B+p*p*(l+(hi(l)+1/lo(1-p*p))**2/2)*(D/f))/(1+m)+p*p*l*(D/f)/(1+lo(1-B)))
 # Reverse pressure constants. In the last two rows the original Jensen comparison suffices.
 fs=expl(Q('1.33')*p-Q('3.323')*A/(3*(1+Q('.75')*A*6/Q('3.323'))))/(6*(1+Q('.75')*A*Q('1.33'))**2)
 f1=Q((fs*10**6)//1,10**6)
 if i<=3:
  nu0,nu1,reverse,_,half,price=ps('.108 .185 .28 .162 .061 .137')
  nu1,beta=ps(['.194 .1662','.196 .1651','.198 .1639'][i-1])
  assert nuUpper(p,aCap)<nu1
  ma,mb=ps('1.12837 1.12838')
  zz=p*mb-p*ma**3/(3*(1+Q('.75')*p*mb))-p*p*ma*ma/(2*(1+2*p*mb/3))
  assert lo(pi0)/8*expl(zz)/(1+2*p*mb/3)>beta
 else:
  nu0,nu1,reverse,half,price=ps('0 .254 1 .104 .177')
  beta=lo(pi0)/8*expl(2*p/lo(pi0))/(1+4*p/(3*lo(pi0)))
  cp=15*lo(pi0)/144*expl(Q('1.806')*p)/(1+Q('.75')*Q('1.806')*p)**4
  cn=3*hi(pi1)/(16*Q('1.14')**2*lo(Q('1.14')))
  assert (cn-cp)/2<half
  def gamma(a,R):
   r=Q(R);return p*(hi(pi1)/(4*lo(2*r))*3+a*2/r)+a*(15*hi(2*pi1)/(8*r*lo(r))+a*6/(r*r))
  assert gamma(A,2)/2<nu1 and gamma(A,3)<Q('.5')
  assert A<=Q('.164')
 price=Q('.1325')
 useNew=(i in [1,2])
 if useNew:
  k4=Q(4,3)
  # The signed coefficient of ell in this line is negative. Keep the lower endpoint.
  t1=Q('3.2')*t/9
  Z1=pp(Q('5.562')+ang*p*l,ang*p*la,-Q('5.562'))
  coef = p*p/(16*t1*(2-Q('1.25')*p))-b*b/(Q('6.4')*t)
  Phat=add(times(Z1,k4*t1/2),pp(k4*coef*(ll if coef<0 else l)-(1-B)*(1-B*l)/3,k4*p*mu*la/4))
 else:
  k4=Q(1)
  Phat=add(times(Z,t/2),pp(p*p*l/(4*t*(2-Q('1.25')*p))-b*b*l/(Q('6.4')*t),p*mu*la/2))
 vmax=mx(Phat); Tmax=D/f
 wf=k4*D/((1-B)*Q('6.4')*t)
 assert delta*(1-reverse*p*p)>max(wf+vmax*Tmax/(1-B),
    nu1*Tmax+(1-nu1)*(wf+vmax*Tmax/(1-B)),wf)
 beta=ps('.17450 .17349 .17243 .17128 .17005')[i-1] # R270 direct radial slope
 assert beta>half and p*Q('.1738')>f1*b*b/2
 if not useNew: assert ang*t*p/2+p*p/(4*t*(2-Q('1.25')*p))-b*b/(Q('6.4')*t)>0
 outs=[]
 for v in [nu0,nu1]:
  cons=delta*((1-reverse*p*p)*f1+b*(beta-half*delta))-f1*(1-v)*wf-p*price*h+Q('.049')*b*(1-B)/48
  assert cons>0
  trap=add(times(Phat,f1*(1-v)/(1-B)),add(times(H,p*price),pp(f1*v+(p*Q('.1738')-f1*b*b/2)*l)))
  out=add(times(Cx,cons),times(trap,-D))
  outs.append(mn(out))
 return min(outs),y,D,Veff



bs=tuple(sorted(set([Q(i,100) for i in range(0,93,2)]+[Q(i,200) for i in range(150,185)]+[Q('.9241')])))
mins=[]
for i,row in enumerate(rows,1):
 vals=[]
 for ll,lh in zip(bs,bs[1:]):
  v,y,D,Ve=test(i,row,ll,lh)
  if v<=0: print('FAIL',i,float(ll),float(lh),float(v),flush=True)
  vals.append(v)
 mins.append(min(vals)); print(i,len(vals),float(min(vals)))
print('overall',float(min(mins)))
assert len(bs)==74
# Center lower bound 1/sqrt(50) > .1414 at n=51, then endpoint check.
assert Q('.1414')**2<Q(1,50)
assert (1-Q('.1414'))**2<Q('.74')

# Geometry ranks: χ>=1/7 for d=49. The single-dimension odd gap in S98zzv.
d=48; sig=Q('.197'); lam=1+sig; C=Q('.38')**2+4*lam; k=d+C/2
assert (1-Q(1,7))**2<Q('.74') # actual d=48 only strengthens 1/7
assert k>16*(1-sig)
Fg=sig*k/(1-sig)+(1-sig)*C*(d+C/4)/(4*(k-16*(1-sig)))
assert Fg<15 and (15-Fg)**2>64*lam/d*(1+2*lam/(d-4))

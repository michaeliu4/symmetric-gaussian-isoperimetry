from fractions import Fraction as F
from math import isqrt
def q(x):return F(str(x))
def rt(x,up=True):
 den=10**30;return F(isqrt(x.numerator*den*den//x.denominator)+int(up),den)
l,P=q('.25083'),q('.25342')
def root(N):return (rt(4*N*(1-N)+P*P*N*N)+P*N)/2
def width(h,N,cn=q('.73')):
 t=h*h;term=q(1);fs=term
 for j in range(1,11):term*=t/(2*j+1);fs+=term
 fs+=2*term*t/23
 return N*(1+(t-l/cn)*fs)+3*P*P*(fs-1)**2/(16*t)
def covpoly(d,h,A,cost=q('.809')):return cost*(d*A*A+P*A-1)

# R287 improved angular price and heavy-normal contradiction.
A0=q('.33');C=q('1.915')/(q('12.8')*A0);h=P*(q('.647')+q('1.1')*q('.051'))/(q('12.8')*A0);B=q('.223')*P
j=(h+P*P*A0*(q('6.4')/q('1.6825')-1)+B*(1-C/2)+(h+q('.33')*P+C*B)**2/(4*C*(1-B/2)))/(1-C)
assert j<q('.290') and A0/(1-C)<q('.604')
ratio=q('.604')/(1-q('.290')*q('.87'))
assert ratio<q('.809') and ratio*q('.87')*P*P<q('.04514')
for d,am,A,N,m,c,uf in [(25,'.20276','.223','.264','.4085','.555','1.34'),(26,'.19948','.2204','.273','.412','.5668','1.327')]:
 am,A,N,m,c,uf=map(q,[am,A,N,m,c,uf]);T=q('.862')*(d*A*A+P*A-1);Q0=1-P*A
 mu=(A+P*(1+P*rt(q('.87')*q('1.722')**2)/2)*T/Q0)/(rt(Q0,False)*(1-P*P*q('.87')*T/Q0))
 assert mu<q('.33')
 mm=(rt(4*N*(1-N)+q('.254')**2*N*N,False)-q('.254')*N)/2;assert mm>m and mm/(1-N)>c
 t=q('.215');Ha=1/am-q('.25');Ht=1/t-q('.25')
 PC=m/(P*(1-m/Ha));WC=m/((1+c)*(1-m*(1+c)/((1+t)*Ht)))
 gap=PC*(c-t)**2-q('.809')*(d*t*t+P*t-1)
 wg=WC*(c-t)**2-(q('.25')-t)+q('.90')*(q('.25')-t)**2
 assert gap>0 and wg>q('.00056')
 assert min(1-q('1.8')*(q('.25')-a)-2*WC*(c-a) for a in [t,A])>0
 def diff(a):
  x=q('.25')-a
  return q('.604')*(d*a*a+P*a-1)+q('.290')/l**2*(P*x-q('.68')*(WC*(c-a)**2-x+q('.90')*x*x))-PC*(c-a)**2
 assert diff(0)+diff(2)-2*diff(1)>0 and max(diff(t),diff(A))<q('-.0024')
 assert width(uf,N)<1
 print('R287 normal',d+1,'mu/Tgap/Wgap/endpointdiff/width',float(mu),float(gap),float(wg),float(max(diff(t),diff(A))),float(width(uf,N)))

# R289 two simultaneous Schur costs and the directional exterior chord.
for d,am,A,N,F0,R0,sigma,cn,cZ,t,Lcap,Gcap,vcap,recap in [(25,'.20276','.2201','.264','.476','.01388','.55','.610','.646','.2159','.00994','.01469','2.289','.01420'),(26,'.19948','.2174','.273','.482','.01477','.54','.626','.663','.21332','.01072','.01586','2.590','.01550')]:
 am,A,N,F0,R0,sigma,cn,cZ,t,Lcap,Gcap,vcap,recap=map(q,[am,A,N,F0,R0,sigma,cn,cZ,t,Lcap,Gcap,vcap,recap])
 assert root(N)<F0 and q('.052')*(d*A*A+P*A-1)<R0
 Cn=max(f/(1-N+l*f)+R0/(sigma*f) for f in [q('.119'),F0])
 Cz=max(f/(1-N+l*f)+R0/f*(1/sigma+1/(1-q('.73')*P)) for f in [q('.119'),F0])
 assert Cn<cn and Cz<cZ
 r0=q('.486')*l;eta=q('.943');U=(A/(q('.477')*l))**2*(1+1/sigma)
 ac=(1+l)*r0*cZ/((1+r0)*(1+cZ));al=(1-P*cZ)/(1+cZ)-ac*(1/cZ-l);QQ=l*ac
 Z0=al-QQ+l/q('.735');R1=eta*al-QQ*U;X=P*(1+P/q('.68'));Y=q('.90')*l
 beta=q('.604')*P*P/(eta*(1-P*cZ));gamma=q('.290')/(eta*(1-P*cZ))-(1-eta)/eta
 assert gamma>0 and Z0>q('.759') and q('.279')<R1<q('.287')
 coef=(Z0-R1)*beta-gamma*QQ;den=Z0-R1+gamma*R1
 assert coef/den>q('.034') and coef*d-gamma*Y>0
 def G(a):return (coef*(d*a*a+P*a-1)+gamma*(X*(q('.25')-a)-Y*(q('.25')-a)**2))/den
 Gmax=max(G(am),G(A));assert Gmax<Gcap
 low=q('.04514')*(d*t*t+P*t-1)
 def Lhigh(a):return (X*(q('.25')-a)-Y*(q('.25')-a)**2-QQ*(d*a*a+l*a-1))/(Z0+q('.37')*R1)
 assert -X+2*Y*(q('.25')-am)-QQ*(2*d*am+l)<0
 lowratio=P*P*q('.39')*q('.604')/(1-q('.290')*q('.39'))
 assert low<Lcap and Lhigh(t)<Lcap and lowratio*(d*A*A+P*A-1)<Lcap
 assert Lcap/(2*t**4)<vcap and 4-2*d*t*t-3*P*t>0
 rec=Gcap/(2*(1-Lcap/2)*(1-rt(cn*P/(2-Lcap)))**2);assert rec<recap
 sf=1-(1-l/cn)*N;assert sf>(q('.844') if d==25 else q('.836'))
 print('R289',d+1,'Cn/Cz/Gamma/Lambda/vS/reciprocal/Sigma/lowratio',*[float(z) for z in [Cn,Cz,Gmax,max(low,Lhigh(t)),Lcap/(2*t**4),rec,sf,lowratio]])

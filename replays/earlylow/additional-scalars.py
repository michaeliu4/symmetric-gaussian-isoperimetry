from sympy import Rational as Q, symbols, Poly
from math import isqrt
s,z,x=symbols('s z x')
def q(v):return Q(str(v))
# S99u II opposite-sign covariance quartics, with the favorable cubic removed.
m=q('.92')+q('.04')*z
cs=1-q('.247')*(s+q('.31766'))
pol=q('1.05')*(s-m+m*cs)**2-cs*(s-m)*(q('.42')*m*m+(s+m)*(s-q('.247')-q('.32')))
pol=Poly(pol-q('.42')*cs*(q('.04')*z)**3,z)
assert pol.degree()==2
c=[pol.nth(0),pol.nth(0)+pol.nth(1)/2,sum(pol.nth(i) for i in range(3))]
for i,p in enumerate(c):
 a,b,c0,d,e=[Poly(p.subs(s,x+q('2.2')),x).nth(j) for j in [4,3,2,1,0]]
 vals=[a,b-q('1.11'),e-q('.097'),c0-q('.4')*b-d*d/(4*e)-q('.70')]
 assert min(vals)>0
 print('S99u opposite quartic',i,[float(v) for v in vals])

# S99y, p>=1 unbounded tail: the explicit uniform final losses.
loss=q('.64')*q('.717')+q('.021')+q('1.477')*q('.45')*q('.847')+q('.171')/q('.310')*q('.45')*q('1.147')+(q('1.419')*q('.717')/q('1.4')**6+q('1.745')**2*q('2.835')/q('1.60')**2+q('1.37')**2/q('1.60')**2)/q('4.6')
drift=q('.870')**2*q('2.176')*q('2.19')**2/(4*q('6.95'))
assert loss<q('2.26') and drift<q('.287') and q('2.887')-q('.247')-loss-drift>0
print('S99y tail losses, positive reserve',*[float(v) for v in [loss,drift,q('2.887')-q('.247')-loss-drift]])

# R335 reciprocal variance thresholds using upward square-root brackets.
def up(v):return Q(isqrt(int(v*10**60))+1,10**30)
for k,values in [(9,'.33492 .34098 .73 .023 .2864 .00535 .06955 .01870'),(10,'.31766 .32285 .67 .0175 .2755 .004 .06290 .01362')]:
 l,P,w,G,a,q0,de,V=map(q,values.split());tau=P*w;t=l*a
 rhs=G+2*up((tau*G-G*G)*q0)+P*(2*w+2*de-3*a)*up(q0*V)+(tau-2*t)*V
 margin=2*(1-q0)*V-rhs
 assert margin>0
 print('R335 variance threshold',k,float(margin))

for k,data in [(9,'.00535 1.904 .2864 .805 .01870 2.381'),(10,'.004 1.885 .2755 .829 .01362 2.288')]:
 q0,X,a0,s0,V,cap=map(q,data.split());qp=q0/(1+q0);zeta=up(2*qp+qp*qp)-qp
 bound2=((1+2*zeta)*X*X+V/(a0*a0))/s0
 assert cap*cap>bound2
 print('R335 raw frame norm squared margin',k,float(cap*cap-bound2),float(up(bound2)))

for k,data in [(9,'.34098 .023 .805 1.676'),(10,'.32285 .0175 .829 1.679')]:
 P,G,s0,claim=map(q,data.split())
 gap=1+q('.684')-P*P*G/(q('.684')**2*s0)
 assert gap>claim
 print('R333 position-orthogonal gap',k,float(gap))

def down(v):return Q(isqrt(int(v*10**60)),10**30)
for k,data in [(9,'.3349 .341 .3329 .2864 11 .323 .785 .54 .023 .36 .73 1.904 1.785 .0107 1.22 .02769'),(10,'.3176 .3229 .3159 .2755 12 .285 .72 .47 .0175 .325 .67 1.885 1.778 .008 1.27 .01955')]:
 l,P,A,a0,d,j,c,ell,G,v,w,X,M,Lmax,h,wcap=map(q,data.split());sg=q('.684')
 eta=(1-P*A)**2*(1+q('.45')*l*l)**2
 beta=q('.570')*P*P/(eta*(1-P*c));gamma=j/(eta*(1-P*c))-(1-eta)/eta
 Js=beta+gamma*ell*P*P;Dcross=G/Js
 ac=(down(P*P+4*d*(1+Dcross))-P)/(2*d)
 u=up(1-(1-P*P/4)*(X*a0)**2)+P*X*a0/2
 cross=l*X*ac**3*(X-u)**2/(u*(1-u*X*ac*ac))-G
 low_slope=3+2*u*X*A*A/(1-u*X*A*A)
 high_slope=2+(2-P*A)/Dcross
 assert cross>0 and low_slope<5 and high_slope>7 and M-u*X>0
 term=Q(1);total=term
 for n in range(1,11):term*=h*h/(2*n+1);total+=term
 term*=h*h/23;total+=2*term
 width=v*(1+(h*h-l/w)*total)+3*P*P/(16*h*h)*(total-1)**2
 wr=G/(2*(1-Lmax/2)*(1-up(w*P/(2-Lmax)))**2)
 assert width<1 and a0*h>q('.347') and wr<wcap
 print('R333 frame and width',k,*[float(t) for t in [cross,low_slope,high_slope,u*X,width,wr]])

moment=Q(1);vals={}
for n in range(1,9):
 moment*=Q(2*n-1)/(1-q('.341')**2/(4*(2*n-1)))
 vals[2*n]=moment
assert vals[2]<q('1.03') and vals[4]<q('3.121') and vals[6]<q('15.70') and vals[16]<q('2151000')
assert ((1-q('.341')**2/4)*q('6.2')-1)**2>4*q('6.2')
print('R335 coordinate moments',*[float(vals[n]) for n in [2,4,6,16]])
for k,data in [(9,'.33492 .34098 .2864 .00535 .01870 1.070 1.518 .152'),(10,'.31766 .32285 .2755 .004 .01362 .909 1.157 .1283')]:
 l,P,a0,q0,V,c1,c2,c=map(q,data.split());kk=3/(1-P*P/4)
 first=(kk*(up(q0)/2+up(q0*V))+up((q('15.70')+2*kk*q('3.121')+kk*kk*q('1.03'))*V))/(1-P*P/12)
 second_power=(q('6.2')*V)**6*q('2151000')*(1/q('.347')-1)**2
 mixed=q0*q0*12*(q('3.121')+2*c1+c2)/(2+l*a0)**2
 assert first<c1 and second_power<c2**7 and mixed<c**4
 print('R335 mixed fourth moment',k,float(first),float(c**4-mixed))

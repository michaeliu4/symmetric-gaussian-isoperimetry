# R193-194. Reproduce entropy table, chord and intermediate-angle integrations.
from fractions import Fraction as F
from math import factorial as fac
def f(*a):return tuple(map(F,a))
pi0=F('1.77245385090')
def M(j,t,n=64):
 return F(8,3)/pi0*sum((-1)**i*t**(2*i+5+j)/(fac(i)*(2*i+5+j)) for i in range(n+1))
def row(i,k):
 Z,X,R,a,c,h=f('2.9','.18','.565','.15','2.21','1.75')
 b=F('.15')
 m=lambda j:M(i+j,Z)
 L10=F('.91')*(a*m(3)-k*m(1));L11=k*m(2)-a*m(4)
 L2a=(F('3.2')*k-F('.64')-k*k)*m(2)
 L2b=-(F('.25')+k/3)*m(4);L2c=(a/3-a*a)*m(6)
 L4a=-F('.64')*k*k*m(4); L4b=-(F('.214')+F('.254')*k)*m(6)
 L4c=(a/5+k*a/4)*m(8); L4=L4a+L4b+L4c-k*a**3*m(10)/2-a**4*m(12)/4
 Q=(F('1.6')*k-F('1.28'))*m(2)+(F('1.024')*k-F('1.28')*k*k)*X*X*m(4)-((m(4)+k*k*X*X*m(6))-F('.36')*(M(i+4,h)+k*k*X*X*M(i+6,h)))/4
 m0=F('.4')/R**3*(1+(k-F('.8'))**2/(F('3.2')*k))**2
 Q-=m0*((m(1)-M(i+1,c))-c*(m(0)-M(i,c)))
 out=[m(0)*F('.9908'),X*b*L10,X*b*L11,X**2*(L2a+L2b+L2c),X**4*L4,X*R*Q]
 print('table',i,[round(float(v),10) for v in out])
 if not i:
  print('scaled B',float(L2a),float(L2b),float(L2c),float(L4a),float(L4b),float(L4c)); print('scaled signs',float(L2b+3*L2c),float(2*L4a+3*L4b+4*L4c),float(L10+L11),float(F('.91')*(-k*m(1))+k*m(2)))


row(0,F('1.56'))
row(2,F('1.56'))
def p(z):
 z=F(z);return float(M(0,z)*F('.92')**2-M(2,z)*F('.92')+M(4,z)/4)
P=0
for z in [1.35,2,2.45,2.9]:
 X=F('.18');Y=F('.565');z=F(str(z));L=F('.0693')*z**4/4
 h=(X*z)**2
 D=(sum(h**j/j for j in range(2,30))+h**30/(30*(1-h)))/(2*X**2)
 R=1+L*(2+F('.64')*(2*X**2+4*X*Y)*z*z+max(F('.8')*Y*z-1,0))+L*L
 H2=(F('.9908')*sum((-D)**i/fac(i) for i in range(10)))**2/R
 print('variance',float(z),p(z)-P,float(H2)**.5);P=p(z)
def intermediate(X,Y):
 L=(X*Y-X*X)/4
 for i in [0,1]:
  l=F(0); total=F(0)
  for j in sorted({t for t in f('.4','.8','1.2','1.25','1.6','2','2.4','2.8','3') if t<F('.96')/X}|{min(F(3),F('.96')/X)}):
   def mv(k):return (M(k+2*i,j)-M(k+2*i,l))/2**i
   h=X**2*j*j; mu=mv(0); m=lambda k:mv(k)/mu
   d=X**2*m(4)/4+X**4*m(6)/6+m(8)/(2*X*X*j**8)*(sum(h**k/k for k in range(4,40))+h**40/(40*(1-h)))
   J=L*(F('.65') if j<=F('1.25') else 1)
   R=1-F('.085')*max(0,m(2)-F('1.1'))+J*((2+max(0,F('.8')*Y*j-1))*m(4)+F('.64')*(2*X*X+4*X*Y)*m(6))+J*J*m(8)
   ex=sum((-d)**k/fac(k) for k in range(32))
   u=F(1);v=F(20)
   for _ in range(36):
    h=(u+v)/2
    if h*h<R:u=h
    else:v=h
   total += int(F('.75')*F('.9908')*mu*ex/v*10**9)
   l=j
  print(float(X),i,total)

for X,Y in [('.35','.705'),('.4','.737'),('.45','.767'),('.5','.794')]: intermediate(*f(X,Y))
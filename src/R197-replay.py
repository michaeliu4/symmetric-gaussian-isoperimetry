# R197. Intermediate entropy comparison, rational moment sums.
from fractions import Fraction as F
from math import factorial as fac
def f(*a):return tuple(map(F,a))
pi0=F('1.77245385090')
def M(j,t,n=64):
 return F(8,3)/pi0*sum((-1)**i*t**(2*i+5+j)/(fac(i)*(2*i+5+j)) for i in range(n+1))
def row(i,k,cfg):
 Z,X,R,c,o,d,t=cfg;a,h=f('.15','1.65')
 b=F('.15')
 m=lambda j:M(i+j,Z)
 L10=F('.91')*(a*m(3)-k*m(1));L11=k*m(2)-a*m(4)
 L2a=(F('3.2')*k-F('.64')-k*k)*m(2)
 L2b=-(F('.25')+k/3)*m(4);L2c=(a/3-a*a)*m(6)
 L4a=-F('.64')*k*k*m(4); L4b=-(d+t*k)*m(6)
 L4c=(a/5+k*a/4)*m(8); L4=L4a+L4b+L4c-k*a**3*m(10)/2-a**4*m(12)/4
 Q=(F('1.6')*k-F('1.28'))*m(2)+(F('1.024')*k-F('1.28')*k*k)*X*X*m(4)-((m(4)+k*k*X*X*m(6))-o*(M(i+4,h)+k*k*X*X*M(i+6,h)))/4
 m0=F('.4')/R**3*(1+(k-F('.8'))**2/(F('3.2')*k))**2
 Q-=m0*((m(1)-M(i+1,c))-c*(m(0)-M(i,c)))
 out=[m(0)*F('.9908'),X*b*L10,X*b*L11,X**2*(L2a+L2b+L2c),X**4*L4,X*R*Q]
 print('table',i,[round(float(v)/(2 if i else 1),8) for v in out])
 if not i:
  print('scaled B',float(L2a),float(L2b),float(L2c),float(L4a),float(L4b),float(L4c)); print('scaled signs',float(L2b+3*L2c),float(2*L4a+3*L4b+4*L4c),float(L10+L11),float(F('.91')*(-k*m(1))+k*m(2)))


for X,R,Z,k in [('.2','.585','2.38','1.47'),('.22','.604','2.2','1.41'),('.24','.622','2.1','1.41'),('.27','.647','2','1.41')]:
 X,R,Z,k=f(X,R,Z,k);h=F('1.65')
 c=F(int(125/R),100)
 d=F(1,6)+(X*Z)**2/8/(1-(X*Z)**2)
 t=F(1,5)+(X*Z)**2/7/(1-(X*Z)**2)
 o=F(1,2)-X*(R-X)*h**4/(48*(1-F('.8')*h*X)**2*(1-F('.8')*h*R))
 cfg=Z,X,R,c,F(int(o*100),100),F(1+int(1000*d),1000),F(1+int(1000*t),1000)
 print(list(map(float,cfg)))
 row(0,k,cfg); row(2,k,cfg)

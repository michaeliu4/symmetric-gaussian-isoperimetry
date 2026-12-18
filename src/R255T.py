from fractions import Fraction as F
from math import comb
rows=['.040 .105 1.690 2.640 3.88','.040 .120 1.610 2.380 3.80','.045 .125 1.700 2.540 3.32','.045 .135 1.660 2.400 3.02','.050 .147 1.685 2.403 2.88','.055 .172 1.660 2.186 1.91']
def signs(c,d,f):
 j=F(c);k=F(d)-j
 y=[f(j+i*k) for i in range(4)]
 a=y[0];b=(-11*y[0]+18*y[1]-9*y[2]+2*y[3])/6
 z=(2*y[0]-5*y[1]+4*y[2]-y[3])/2
 return [a,a+b/3,a+(2*b+z)/3,y[1]]
for row in rows:
 A,p,K,C,H=map(F,row.split());r=F('.04')/A
 w=lambda s:K+C*(s*s-1)+H*(s-1)**2*(1+s)
 v=lambda s:F('1.574')*s*s+F('.566')*(s*s-1)+F('4.05')*(s-1)**2*(1+s)
 D=lambda s:w(s)-r*r*v(s)-(1-r)**2/(p-F('.1'))
 E=lambda s:F('.0165')-F('.016')*(s-1)-A*A*(1/(p+F('.012'))-w(s))
 print(min(float(min(signs(F(i,100),F(i+1,100),D))) for i in range(118,190)),min(float(min(signs(F(i,100),F(i+1,100),E))) for i in range(100,250)))

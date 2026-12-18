from fractions import Fraction as F
from math import comb
rows=['.026 .040 1.639 1.063 5.70','.035 .060 1.662 .803 5.67']
def signs(c,d,f):
 j=F(c);k=F(d)-j
 y=[f(j+i*k) for i in range(4)]
 a=y[0];b=(-11*y[0]+18*y[1]-9*y[2]+2*y[3])/6
 z=(2*y[0]-5*y[1]+4*y[2]-y[3])/2
 return [a,a+b/3,a+(2*b+z)/3,y[1]]
for row in rows:
 A,p,K,C,H=map(F,row.split());r=F('.04')/A
 w=lambda s:K*s*s+C*(s*s-1)+H*(s-1)**2*(1+s)
 v=lambda s:F('1.574')*s*s+F('.566')*(s*s-1)+F('4.05')*(s-1)**2*(1+s)
 D=lambda s:w(s)-r*r*v(s)-(1-r)**2/(p-F('.1'))
 E=lambda s:F('.0165')-F('.016')*(s-1)-A*A*(1/(p+F('.012'))-w(s))
 print(min(float(min(signs(F(i,100),F(i+1,100),E))) for i in list(range(100,118))+list(range(190,250))))

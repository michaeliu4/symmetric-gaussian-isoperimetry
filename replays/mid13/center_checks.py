from fractions import Fraction as F
from math import isqrt
def rt(x,up=0):
 d=10**30;return F(isqrt(x.numerator*d*d//x.denominator)+up,d)
U=F('.28194');q=F('.921')
for vals in [('G280 preliminary','.231','1.01','.779','.27717','2.73','.19','.9318','.402'),('G281 preliminary','.234','1.01','.779','.269','2.73','.19','.93153','.394'),('G282 preliminary','.358','1.01','.779','.262','2.67','.215','.91626','.4501'),('G280 final','.231','.398','.645','.27717','2.73','.19','.945','.367'),('G281 final','.234','.398','.645','.269','2.73','.19','.945','.359'),('G282 final','.358','.390','.644','.262','2.67','.215','.937','.394')]:
 name=vals[0];D,L,T,a,den,co,ml,nuh=map(F,vals[1:])
 m=rt(q-U*U*D*(L+(rt(L,1)+rt(T/q,1))**2/2))
 jt=(2/F('1.65')+1/den)*(F('3.26')*T+co*L)
 nu=(a+U*D*(T+U*rt(L*jt,1))/q)/m
 print(name,float(m),float(nu));assert m>ml and nu<nuh

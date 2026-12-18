"""All-coefficient comparison of new native ring adapter with actual SymPy QQ."""
from flint_ring import ring,QQ
from sympy.polys.rings import ring as symring
from sympy.polys.domains import QQ as symQQ
from fractions import Fraction
R,x=ring('x',QQ);S,y=symring('x',symQQ)
for degree in [1,6,13,32,84]:
 a=[Fraction((-1)**j*(j*j+3),10**20+j+7) for j in range(degree+1)]
 p=sum(QQ(z.numerator,z.denominator)*x**j for j,z in enumerate(a));q=sum(symQQ(z.numerator,z.denominator)*y**j for j,z in enumerate(a))
 operations=[(p,q),(p.diff(x),q.diff(y)),((p+(x+2)**3)*(p-x/3), (q+(y+2)**3)*(q-y/3)),((p/QQ(7,11))**2,(q/symQQ(7,11))**2)]
 for pp,qq in operations:
  dp,ip=pp.clear_denoms();dq,iq=qq.clear_denoms();assert pp.degree()==qq.degree()
  for j in range(pp.degree()+1):assert Fraction(ip.get((j,),0),dp)==Fraction(int(iq.get((j,),0)),int(dq))
 print('all exact coefficients agree at degree',degree,flush=True)

from sympy import symbols, Rational as Q, Poly
r=symbols('r')
a=lambda x:Q(str(x))
for C in ['diagonal','coupled']:
 beta=a(.62) if C=='diagonal' else 0
 for T in map(a,[0,.451]):
  V=T*(a(1.233)/2+r*r/(2*a(.9516))+a(1.14)*r)
  N=T*(a(2.374)*(1-r*r)+a(.22)*(a(1.233)+a(1.14)*r))/a(1.725)
  for u in map(a,[.480,2.355]):
   low=a(.466)-a(.090)*T if C=='diagonal' else a(.462)-a(.091)*T+a(.63)*(u-a(.480))
   p=Poly(((1-beta)*u+a(.484)*beta-low)*(1-a(.389)*V)-(1+a(.0393)*beta)*a(.0484)*(N+(a(1.23)-a(.389)*V)*u*u+a(.346)*u**3),r)
   test=[p.eval(0),p.eval(1)]
   lead,lin=p.nth(2),p.nth(1)
   if lead>0 and 0< -lin/(2*lead)<1:test.append(p.eval(-lin/(2*lead)))
   assert min(test)>0
   print(C,float(T),float(u),float(min(test)),flush=True)

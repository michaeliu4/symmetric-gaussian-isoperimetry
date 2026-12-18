import sympy as p
s=p.Symbol('s'); Q=p.Rational
rho=s+Q('.0445')*s**2
for i in range(3):
 h=[Q('1.389'),Q('1.413')-Q('.12')*s,Q('1.465')-s/4][i]
 k=[Q('.311993146'),Q('.311993146')-Q('.0144')*(rho-Q('.20178')),Q('.2692')+(Q('1.0445')-rho)/16][i]
 H=h*h-Q('.455')**2-s*k
 q=p.Poly((1+s**2)*(4-Q('.0027')+(1-s**2)*H)**2-32,s);d=q.degree();a,b=[(0,Q(1,5)),(Q(1,5),Q(2,5)),(Q(2,5),Q(4,5))][i]
 vals=p.Poly(sum(q.nth(k)*(1+s)**(d-k)*(a+b*s)**k for k in range(d+1)),s).all_coeffs(); assert min(vals)>[Q(".5073"),Q(".3961"),Q(".00250")][i]; print(i,d,[float(v)for v in vals],min(vals))


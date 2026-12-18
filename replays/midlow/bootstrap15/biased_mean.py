import sympy as S
from math import comb
p,r,x=S.symbols('p r x');q=S.Rational
def bern(expr,var,left,right):
 P=S.Poly(S.expand(expr.subs(var,left+(right-left)*var)),var);d=P.degree()
 z=min(sum(P.nth(k)*q(comb(j,k),comb(d,k)) for k in range(j+1)) for j in range(d+1))
 assert z>0;return z
f=-q('.45')*p**3+(-q('2.95')*r**3+q('4.95')*r*r-q('.55'))*p*p+r*r*(q('3.66')*r*r-q('6.37')*r+q('1.16'))*p+q('.55')*r*r
disc=S.cancel(-2*10**7*S.discriminant(f,p)/(r*r*(r-1)**2))
for a,b in zip(map(q,['.5','.95','1']),map(q,['.95','1','1.6'])):print('disc',float(bern(disc,r,a,b)))
assert S.expand(f.subs(r,1)-(p-1)**2*(11-9*p)/20)==0
for c,cuts in [(q('.35'),list(map(q,['0','1','1.1','1.2']))),(q('.285'),list(map(q,['1.1','1.5'])))]:
 ff=S.expand(f.subs(r,1+c*(p*p-q('1.36'))))
 for a,b in zip(cuts,cuts[1:]):print('curve',c,float(bern(ff,p,a,b)))
 if c==q('.285'):
  coeff=S.Poly(S.expand(ff.subs(p,q('1.5')+p)),p).all_coeffs();assert min(coeff)>0;print('positive tail',float(min(coeff)))
print('S98zzzt biased-mean support PASS')

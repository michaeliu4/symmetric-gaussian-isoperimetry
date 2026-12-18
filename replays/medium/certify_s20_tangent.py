# Exact Bernstein certificate for S20's changing derivative fit.
import sympy as s
from math import comb
x=s.Symbol('x');q=s.Rational
h=q('.015')+q('.104')*x;L=q('.183')+h;F=q('1.229')*(h+q('.0929'))+q('.0041')
h1=4*L*L+2*L*F/q('.29');h2=q('1.961')-q('.197')/q('.70');den=h1+h2
checks={'Z constant':(q('.075')+q('.65')*(h-q('.015')))*den-(F*F+2*L*F*q('.29')+q('.197')*q('.35')/2+q('.237')*h1),'n slope':q('.354')*den-h1,'D slope':q('.297')*den-q('.598')**2*h2}
for name,pol in checks.items():
 p=s.Poly(s.expand(pol),x);n=p.degree();bc=[sum(p.nth(j)*q(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
 assert min(bc)>0,(name,bc)
 print(name,'Bernstein margin',float(min(bc)))
print('All S20 changing-fit rational tangent bounds pass.')

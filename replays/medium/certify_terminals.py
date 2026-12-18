"""Exact polynomial certificates, independently expanding the archived rational formulas.
Uses symbolic arithmetic, not the original interpolation or rounded output signs.
The analytic reduction to these face polynomials remains a separate premise.
"""
from pathlib import Path
import sympy as s
from itertools import product
from math import comb
from fractions import Fraction as F
x=s.Symbol('x')
root=Path(__file__).parent

def load(name):
    ns={}; txt=(root/(name+'-replay.py')).read_text(); exec(txt[:txt.index('def check(')],ns); return ns['poly']

def bern(expr):
    p=s.Poly(s.cancel(expr),x,domain=s.QQ); n=p.degree()
    return [sum(p.nth(j)*s.Rational(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
def split(a):
    l=[a[0]];r=[a[-1]]
    while len(a)>1:
        a=[(u+v)/2 for u,v in zip(a,a[1:])];l.append(a[0]);r.append(a[-1])
    return l,r[::-1]
def cert(a,depth=0):
    if min(a)>0:return (min(a),depth,1)
    assert depth<16,('no certificate',depth,float(min(a)))
    l,r=split(a);u,v=cert(l,depth+1),cert(r,depth+1)
    return min(u[0],v[0]),max(u[1],v[1]),u[2]+v[2]
rows=[]
p=load('G305')
for row in product([0,1],[0,1],[0,F('.129')],[0,F('.29')]):
    expr=p(s.Rational('.45')*x,*row)-s.Rational('.006');rows.append(('G305',row,expr))
p=load('G308')
for i,l in product([0,1],[0,F('.31')]):rows.append(('G308',(i,l),p(s.Rational('.49')*x,i,0,l)))
p=load('G309')
for i,l in product(range(4),[0,F('.306')]):
    z=s.Rational('.26')+(s.Rational('.21')*x if i<2 else -s.Rational('.26')*x)
    rows.append(('G309',(i,l),p(z,i,0,l)))
p=load('G310')
for i in range(4):
    for l in ([0,F('.16')] if i<2 else [F('.16'),F('.306')]):rows.append(('G310',(i,l),p(s.Rational('.26')*x,i,0,l)))
for name,row,expr in rows:
    a=bern(expr);lo,depth,leaves=cert(a)
    print(name,row,'degree',len(a)-1,'margin',float(lo),'depth',depth,'leaves',leaves,'endpoints',float(a[0]),float(a[-1]))
print('All',len(rows),'face polynomials strictly positive; G305 margins are AFTER subtracting .006.')

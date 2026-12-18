"""Exact scalar audit. No finite-rank cutoff is used for the continuation checks.
Run with Python 3 and SymPy. Table arithmetic uses fractions.Fraction only.
"""
from fractions import Fraction as F
from math import factorial, comb
from pathlib import Path
import hashlib
import sympy as s

R=s.Rational
h,g,z,u,Z=s.symbols('h g z u Z', real=True)
c=R(8,135)

def zero(expr):
    assert s.factor(expr)==0, s.factor(expr)

def positive(poly,var,lo,hi,strict=True):
    """Bernstein certificate over the entire rational closed interval."""
    t=s.Symbol('t')
    p=s.Poly(s.expand(poly.subs(var,lo+(hi-lo)*t)),t)
    n=p.degree()
    a=[p.nth(i) for i in range(n+1)]
    b=[sum(a[j]*R(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
    assert min(b)>0 if strict else min(b)>=0, (poly,b)
    return min(b)

v=3-g
gdot=(2*h*(1-g)-g*v)/(h*(v-1))
Y=4*(1-g)/v**3-2*g/(h*v**2)
Ydot=s.diff(Y,h)+s.diff(Y,g)*gdot
zero((2-g)*h*Ydot-4*(2-g)*(1-g)/v**3+(5+4*g*h/v)*Y)
left=4*(2-g)*(1-g)/v**3
right=c*(5-(7-g)*h/2+4*g*h*(1-h/2)/v)
p=s.cancel((left-right)*v**3).subs(g,2*h/5).expand()
expected=4*h-R(16,5)*h**2+R(3712,3375)*h**3-R(896,5625)*h**4+R(704,84375)*h**5
zero(p-expected)
positive(s.cancel((p-h*(4-R('3.2')*h+R('.77')*h**2))/h**3),h,0,2)
positive(4-R('3.2')*h+R('.77')*h**2,h,0,2)
print('PASS inverse-branch ODE and lower-comparison polynomial on 0<=h<=2')

# Independent local expansion, including the source's xi''(0)/xi'(0).
w=s.symbols('w')
hw=w/s.tanh(w)-1
vw=(w*w-hw*hw)/hw
rw=hw+s.log(s.sinh(w)/w)
zero(s.series(2/vw-(R(2,3)+c*rw-c*rw**2/21),w,0,6).removeO())
print('PASS xi(0)=2/3, xi\'(0)=8/135, xi\'\'(0)/xi\'(0)=-2/21')

# Older manuscript's Jensen bounds, certified by odd exponential Taylor sums.
for i,target in enumerate([R('.84'),R('.62'),R('.8')]):
    q=R(4,21)*(i+1)/4+R((i+1)*(i+2),16)
    elo=sum((-q)**j/R(factorial(j)) for j in range(12))
    assert factorial(i)*elo>target
assert R('1.6')*c-R(13,12)*c-(R(1,3)+c/4)/3>-R('.086')
print('PASS older-source Jensen moment bounds and beta_z margin')

# Baseline and continuation margins valid for every z in (0,1/4].
Lmin=R(1,3)-R(2,15)*z*z
positive(Lmin-R('.325'),z,0,R(1,4),False)
assert 1-R(1,24)>R('.95')
betalo=(1-z/3)*(R(1,3)+z*c*(1-R(2,3)*z))+2*z*c*(1-R(4,3)*z)
positive(s.cancel((betalo-R(1,3))/z),z,0,R(1,4))
assert 3*c-R('.325')/3<R('.0695')
assert R('.0695')+R(2,15)/4<R('.103')
betazlo=4*c*(1-2*z)-(1+z/3)*c-(R(1,3)+c*z)/3
positive(betazlo+R('.086'),z,0,R(1,4))
assert betazlo.subs(z,R(1,4))==-R(5,81)
assert R('.95')*(R(1,9)-R('.043'))>R('.064')
assert R('.95')-R('.31')/16-R('.31')**2/(R('.92')*64)>R('.92')
assert R('.31')/R('.92')<R('.34')
assert R('.0695')+R('.31')*R('.103')/(16*R('.92')**2)<R('.072')
assert R(1,3)+R('.072')/4<R('.352')
assert R('.172')+R('.103')*R('.352')/4+R('.31')*2*R('.103')**2/(256*R('.92')**3)<R('.183')
# The quotient by z is used because strictness is for z>0, not at its limit 0.
dut_upper=-1+(R('.34')**2/16+R('.68')/4)*z+(2-z)*(R(1,3)+R('.072')*z)
positive(s.cancel((-R(1,3)-dut_upper)/z),z,0,R(1,4))
Q=-2*Z+u*(Z**2-1)/(1+u*Z)
zero(s.diff(Q,u)+(1-Z**2)/(1+u*Z)**2)
zero(s.diff(Q,Z)+1+(1-u**2)/(1+u*Z)**2)
zero(s.diff(Q,u,2)-2*Z*(1-Z**2)/(1+u*Z)**3)
zero(s.diff(Q,u,Z)-2*(Z+u)/(1+u*Z)**3)
zero(s.diff(Q,Z,2)-2*u*(1-u**2)/(1+u*Z)**3)
assert 4*(1+R('.34')/4)*R('.352')+2*R('.183')<R('1.9')
assert R('.064')-R('1.9')*R('.31')/16>0
assert R('.31')/3-R('.103')==R(1,3000)
print('PASS full moving-rank continuation margins for every 0<u<=1/2')

# Certified small-rank table; pi bounds from Machin's identity and alternating atan.
def atan_inv(d,n):
    return sum(F((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(n))
pi0=16*atan_inv(5,42)-4*atan_inv(239,43)
pi1=16*atan_inv(5,43)-4*atan_inv(239,42)
s0,s1=F('.79788455'),F('.79788457')
assert s0*s0<2/pi1 and s1*s1>2/pi0

def bound(k,y,upper,cdf=True):
    ck=(s1 if upper else s0) if k%2 else (F(1) if k==2 else F(1,2))
    d=18 if upper else 17
    return ck*y**(k if cdf else k-1)*sum((-y*y/2)**i/F(factorial(i)*(k+2*i if cdf else 1)) for i in range(d+1))
rows=[(670,1,97410,49645,49649),(670,2,148906,49137,49141),(670,3,185192,49253,49257),(630,2,141013,52174,52177),(630,3,177303,52086,52090),(630,4,206772,52122,52126),(616,3,174638,52959,52962),(616,4,204108,52954,52957)]
for mass,k,r,lo,hi in rows:
    m,y,q=F(mass,1000),F(r,100000),F(r+2,100000)
    assert y*y>k-1
    assert bound(k,y,True)<m-F(2,10**6)
    assert bound(k,q,False)>m+F(2,10**6)
    assert F(lo,10**5)<bound(k,q,False,False)
    assert bound(k,y,True,False)<F(hi,10**5)
# Endpoint m4: use e^-2 >= odd Taylor polynomial and sqrt(pi)>1.772.
expminus2lo=sum(F((-2)**i,factorial(i)) for i in range(32))
assert F('1.772')**2<pi0
assert 1-3*expminus2lo+F('.31')/(8*F('1.772'))<F('.616')
print('PASS all 8 quantile/CDF/density brackets and m4<.616')

base=Path(__file__).resolve().parents[2]
for rel in ['src/RANK-SCALAR-AND-ENVELOPE-MANUSCRIPT.md','reports/scalar-inputs/ranks.tex','reports/scalar-inputs/order.tex']:
    p=base/rel
    print(hashlib.sha256(p.read_bytes()).hexdigest(),rel)
print('All exact checks passed. Limit, crossing and comparison arguments are proved in reports/scalar.md.')

"""R240 exact polynomial signs, S98zzn algebra, lower exterior means.
All sign decisions use exact fractions. No quadrature.
"""
from fractions import Fraction as F
from math import factorial,isqrt,comb
from pathlib import Path
import sympy as S,json
R=lambda x:F(str(x));sr=S.Rational
out={};b=S.symbols('b')
def bern(expr,lo,hi):
 p=S.Poly(expr,b);n=p.degree()
 return min(sum(co*sum(sr(comb(k,j)*comb(i,j),comb(n,j))*lo**(k-j)*(hi-lo)**j for j in range(min(i,k)+1)) for (k,),co in p.terms()) for i in range(n+1))
for name,g,k in [('near',1-b*b,3-b),('wide',sr('.5'),3-sr('1.90')*b)]:
 L=1+sr('.245')*b;d=1+sr('.514')*b;M=1+(sr('.257')+sr('1.004')*g)*b
 numerator=L*d*M-(sr(1)/6+k/2)*sr('.88623')*b*d*M-k*(1-g*b*b)*L*(M/3-sr('.22155')*g*b)
 pol=S.cancel(numerator/b);assert S.denom(pol)==1
 vals=[bern(pol,sr(0),sr('.19')),bern(pol,sr('.19'),sr('.38'))];assert min(vals)>0
 out['R240_'+name]={'coefficients':list(map(str,reversed(S.Poly(pol,b).all_coeffs()))),'Bernstein':list(map(str,vals))}
a=b;p=lambda x:a*x/(1+a*x)
expr=(2-p(sr('2.05')))*(1+p(1)/5)+sr(5)*a/(3*(1+sr('1.8')*a))-2
assert S.cancel(expr*(1+sr('2.05')*a)*(1+a)*(1+sr('1.8')*a))==a/60+sr(71)*a*a/150+sr(697)*a**3/1500
# Exact interval arithmetic for the Gaussian comparison integral.
def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[1],-x[0]
def mul(x,y):
 z=[a*b for a in x for b in y];return min(z),max(z)
def div(x,y):
 assert y[0]>0;return mul(x,(1/y[1],1/y[0]))
def pt(x):return (x,x)
def atan(d,n):return sum((F((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(n)),F(0))
pl=16*atan(5,42)-4*atan(239,43);pu=16*atan(5,43)-4*atan(239,42)
def sqrtlo(x):
 scale=10**50;return F(isqrt(x.numerator*scale**2//x.denominator),scale)
pih=(sqrtlo(pl)/2,(sqrtlo(pu)+F(1,10**50))/2)
def integral(c):
 z=c/2;x=c*c/4
 elo=sum((x**i/factorial(i) for i in range(101)),F(0));ehi=elo+x**101/factorial(101)/(1-x/102)
 integ=sum((F((-1)**i,factorial(i)*(2*i+1))*z**(2*i+1) for i in range(80)),F(0))
 iu=integ+z**161/(factorial(80)*161)
 return mul((elo,ehi),add(pih,neg((integ,iu))))
for ps,target in [('.38','.586'),('.35','.597'),('.254','.630')]:
 p=R(ps);f1=integral(p);f3=integral(3*p)
 G=mul(pt(F(1,2)),add(pt(F(1)),neg(mul(pt(3*p),f3))))
 H=mul(pt(F(1,2)),add(f3,neg(mul(pt(3*p),G))))
 T=add(add(f1,neg(f3)),neg(mul(pt(2*p),G)))
 mean=div(add(mul(pt(F(2)),T),neg(mul(pt(4*p*p),H))),mul(pt(2*p),T))
 assert mean[0]>R(target)
 out['omega_'+ps]=[str(mean[0]),str(mean[1]),float(mean[0])]
# R240 -> the exact 16/17 roof used in S98zzp and R184.
P=R('.25342');bk=R('.25341390');xk=R('.24988991');C=xk-3*bk+bk*bk/2
roof=3-P/2+C/P
assert -F(1,2)-C/(P*P)>0 and roof<R('.98614')
out['rank16_roof']={'exact':str(roof),'decimal':float(roof)}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2));print('ALL EXACT EXTERIOR CHECKS PASSED')

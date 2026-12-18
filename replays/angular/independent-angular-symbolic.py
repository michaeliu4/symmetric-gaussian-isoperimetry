"""Rebuild angular singleton minors from the stated matrix and certify Bernstein signs.
No original replay imported. All decisions use rational arithmetic. Python 3 + SymPy.
"""
import sympy as S,json,math
from functools import lru_cache
from pathlib import Path
R=S.Rational
u,w,c,om=S.symbols('u w c om'); den=1+u*u
t=2*u/den; h=(1-u*u)/den;p=h*h
xx=t**3+w*h**3; f=t*(t-w*h); yy=h-xx
D=3*c-om*t*t; L=c+om-2*om*t*t; N=t*(L+om*t*t)
a=c-9*p*f*f; b=-N+9*p*f*xx; e=-N-om*t*t*h-9*p*f*yy
ff=D-(1-w)*p*(L+9*xx*xx); jj=-p*(L+om*t*h-9*xx*yy)
hh=D+4*om*t*h-w*p*(L+2*om*t*h+9*yy*yy)
# Radicals enter only as squares/products; these are exactly the leading minors.
mins=[a,a*ff-(1-w)*b*b,a*(ff*hh-w*(1-w)*jj*jj)-(1-w)*b*b*hh-w*e*e*ff+2*w*(1-w)*b*e*jj]
polys=[]
for expr,power in zip(mins,[6,8,10]):
 q=S.cancel(expr*den**power)
 assert S.denom(q)==1
 polys.append(S.Poly(q,u,w))
@lru_cache(None)
def trans(n,lo,hi):
 return [[sum(R(math.comb(k,j)*math.comb(i,j),math.comb(n,j))*lo**(k-j)*(hi-lo)**j for j in range(min(k,i)+1)) for k in range(n+1)] for i in range(n+1)]
def bern(poly,lo,hi,wlo):
 n,m=poly.degree(u),poly.degree(w); A=trans(n,lo,hi);B=trans(m,wlo,R(1)); terms=poly.terms()
 # A deliberately separate, simple two-stage coefficient transform.
 tmp=[[sum(co*A[i][ks[0]] for ks,co in terms if ks[1]==k) for k in range(m+1)] for i in range(n+1)]
 coeff=[sum(tmp[i][k]*B[j][k] for k in range(m+1)) for i in range(n+1) for j in range(m+1)]
 return min(coeff)
rows=[('G170','2','1.611','.476','0'),('G173','3.2','2.198','.418','0'),('G173','5','3.26','.374','0'),('G173','7','4.48','.355','0'),('G173','9','5.71','.345','0')]
rows += [('R269',o,cc,cut,'1/7') for o,cc,cut in [('2','1.46','.485'),('2.5','1.696','.456'),('3','1.965','.429'),('3.2','2.079','.420'),('4','2.543','.400'),('5','3.140','.380'),('9','5.562','.350'),('12','7.388','.350')]]
out=[]
for name,oo,cc,cut,wlo in rows:
 vals=[]
 for poly in polys:
  pp=S.Poly(poly.as_expr().subs({c:R(cc),om:R(oo)}),u,w)
  assert pp.degree(u) in [12,16,20]
  for lo,hi in [(R(0),R(cut)),(R(cut),R(1))]:
   value=bern(pp,lo,hi,R(wlo));assert value>0
   vals.append({'exact':str(value),'decimal':float(value)})
 out.append({'source':name,'omega':oo,'c':cc,'cut':cut,'w_min':wlo,'minors':vals})
 print(name,oo,cc,[round(z['decimal'],9) for z in vals],flush=True)
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2))
print('ALL EXACT COEFFICIENTS POSITIVE')

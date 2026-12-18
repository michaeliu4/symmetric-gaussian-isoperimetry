
import sympy as S
from math import comb
from functools import lru_cache
r=S.Rational;s=S.symbols('s')
def bern(P,l,u):
 P=S.Poly(P,s)
 n=P.degree();acc=[r(0)]*(n+1)
 for (i,),c in P.terms():
  for j in range(i+1):acc[j]+=c*comb(i,j)*l**(i-j)*(u-l)**j
 return [sum(acc[k]*r(comb(i,k),comb(n,k)) for k in range(i+1)) for i in range(n+1)]
def strict(P,l,u,n=0):
 z=min(bern(P,l,u))
 if z>0:return z,n
 if n>=12:return z,n
 a,b=strict(P,l,(l+u)/2,n+1),strict(P,(l+u)/2,u,n+1)
 return min(a[0],b[0]),max(a[1],b[1])
d0,d1,d2,c0,c1,g=map(r,['.5057','.320','1.7625','-.354','-1.50','3.10'])
d=d0+d1*(s*s-1)+d2*(s-1)**2*(1+s);j=c0+c1*(s*s-1)
F=r('.32')+r('.67')*s
P=r('.49')+r('.22')*(s-1)
Y=r('.9775')-r('.15')*s;T=(r('.78')*s)**2
spl=[(r(0),r('.7'),P+r('.05')*(1-s/r('.7'))),(r('.7'),r('1.025'),P),(r('1.025'),r(4),P+r('.35')*(s-r('1.025')))]
for l,u,f in spl:
 p0=g*(d-f)-j*j/4
 p1=T*(g*(d-F)-j*j/4)+(g*Y*Y-j*Y+d-F)*(F-f)
 if not l:p1=S.cancel(p1/s)
 print(l,u,*[(float(m),dep) for m,dep in (strict(p0,l,u),strict(p1,l,u),strict(2*g*Y-j,l,u))])
t=S.symbols('t')
w=r('1.175')*s-r('.9775')
for pol in [-j-2*g*w,d+j*w+g*w*w-F]:
 print('tail',S.Poly(pol.subs(s,t+4),t).all_coeffs())
print('mean',float(d0+r('.0225')*(d2*r('.60')-d1/2)))
for b2 in map(r,['.01','.0225']):
 for y in [r(1,2),r(1)]:
  for L in [r(0),(r('.6')-r('.196'))/r('1.65'),r('.451')]:
   delta=r('.0225')-b2*y;X=b2*(y+L);h0=min(r('.6'),r('.196')+r('1.65')*L)
   val=d0+d2*b2*h0-d1*X+c0*delta+c1*(b2*L-delta*X)+g*(b2*L/2+delta*delta)
   print('moment',float(b2),float(y),float(L),float(val))

for Y,bound in zip(map(r,['.85','.88','.90','.91','.92','.94']),map(r,['.520852','.519145','.516322','.514911','.513501','.510682'])):
 Tstar=r('1.82')*(r('1.013')-Y)
 Lstar=r('1.091')*Tstar
 hstar=min(r('.6'),r('.033')+r('2.148')*Tstar)
 vals=[]
 for b2 in map(r,['.01','.0225']):
  for y in [Y,r(1)]:
   for L in [r(0),min(Lstar,max(r(0),(hstar-r('.196'))/r('1.65'))),Lstar]:
    delta=r('.0225')-b2*y;X=b2*(y+L);h0=min(hstar,r('.196')+r('1.65')*L)
    vals.append(d0+d2*b2*h0-d1*X+c0*delta+c1*(b2*L-delta*X)+g*(b2*L/2+delta*delta))
 assert max(vals)<bound
 print('tier',float(Y),float(max(vals)))

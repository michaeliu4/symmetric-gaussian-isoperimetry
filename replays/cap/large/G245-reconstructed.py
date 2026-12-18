"""Reconstruction of G245.md from its explicit formulas and the archived G245a verifier.
Only radial intervals and terminal gain changed to G245 values. Original G245 companion is absent.
"""
from fractions import Fraction as F
def f(x):return F(str(x))
def expdown(r):
 n=2**15
 if r<=0:return 1
 if r>=n:return 0
 D=10**10
 t=D-(r.numerator*D+n*r.denominator-1)//(n*r.denominator)
 for _ in range(15):t=t*t//D
 return F(t,D)
P=f('.79');X=f('.50');x=f('.38')
def pn(t):
 r=t*P
 return t*t/2 + X/P**3*(sum(r**i/i for i in range(3,19))+r**19/(19*(1-r)))
def pp(t):return t*t/2-x*t**3/(3*(1+t*P))
def check(s,S,N):
 acc=0
 for neg in [False,True]:
  for i in range(int((F(5,4) if neg else 3)*N)):
   l,h=F(i,N),F(i+1,N)
   if neg:
    den=(1-f('.8')*l*f('.51')+f('.64')*l*l*f('.27')*f('.13'))**2
    r=pn(h)+h*h/(2*s*s)-f('.25083')*l/S
   else:
    den=(1+f('.8')*h*f('.94')+f('.64')*h*h*f('.27')*f('.44'))**2*(1+f('.8')*h*P)
    r=pp(h)+h*h/(2*s*s)+f('.25342')*h/s
   den+=f('.04')*h**4
   acc+=(f('.444') if neg else f('.696'))/S*expdown(r)*(h**5-l**5)/(5*den)
 print(s,S,float(acc))
 return acc
for N in [20]:
 print('n',N)
 cut=list(map(f,[1,1.18,1.36,1.55,1.70,1.85]))
 for s,S in zip(cut,cut[1:]):assert check(s,S,N)>f('.13')

from math import comb
import sympy as sy
s,t=sy.symbols('s t')
c=sy.Rational
b=c('.25')
r=c('.14')*(1-t**2)/(1-c('.14')*t)
h=c('.89')**2*b*b*s*s*(1+c('.60')*(s-1)-c('.12')*(s-1)**2)
for sl,sr in [('1.18','1.85')]:
 if sl=='0.95':h=c('.89')**2*b*b*s**4
 else:h=c('.89')**2*b*b*s*s*(1+c('.60')*(s-1)-c('.12')*(s-1)**2)
 for lo,hi,hg in [('.62','.73',c('.33')*c('.73')**2*((t-c('.18'))/c('.55'))**3),('.73','.79',t*t*(c('.111')+c('.30')*t))]:
  lhs=h/((1-b*s*t)*(1-b*s*r)**2)+b*c('1.225')*s**3*(hg/t**2)*t*(1-t**2)/(t-r)-c('.04675')*s**4-c('.08')
  num,den=sy.cancel(lhs).as_numer_denom()
  sg=sy.sign(den.subs({s:c(sl),t:c(lo)}))
  for v in [den,num]:
   P=sy.Poly(sg*v.subs({s:c(sl)+(c(sr)-c(sl))*s,t:c(lo)+(c(hi)-c(lo))*t}),s,t)
   M,N=P.degree_list()
   mn=min(sum(z*c(comb(i,k),comb(M,k))*c(comb(j,l),comb(N,l)) for (k,l),z in P.terms() if k<=i and l<=j) for i in range(M+1) for j in range(N+1))
   print(lo,hi,M,N,float(mn))
   assert mn>0

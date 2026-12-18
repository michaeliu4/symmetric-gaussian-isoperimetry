import sympy as S
from math import comb
s=S.symbols('s')
q=s*s;H=(s-1)**2*(1+s)
r=lambda x:S.Rational(str(x))
def check(xx,a,b,k=0):
 out=[]
 for c in xx:
  pol=S.Poly(c,s)
  if pol.is_zero:return k
  n=pol.degree()
  y=S.Poly(c.subs(s, a+s if b is None else a+(b-a)*s).expand(),s)
  if b is None:
   if min(y.all_coeffs())>=0:return k
   continue
  cc=[y.nth(i)/comb(n,i) for i in range(n+1)]
  if all(sum(comb(j,i)*cc[i] for i in range(j+1))>=0 for j in range(n+1)):return k
 assert b!=None and k<12,(a,b,k)
 t=(a+b)/2
 return max(check(xx,a,t,k+1),check(xx,t,b,k+1))
def test(xx,v):
 return max([check(xx,r(a),r(b) if b!=None else None) for a,b in v])

rows=[(28,.040,.105,1.69,2.64,3.88,.23,1.53),(28,.040,.12,1.61,2.38,3.80,.17,1.50),(28,.045,.125,1.70,2.54,3.32,.19,1.55),(28,.045,.135,1.66,2.40,3.02,.17,1.53),(28,.050,.147,1.685,2.403,2.88,.145,1.56),(28,.055,.172,1.66,2.186,1.91,.10,1.55)]

for row in rows:
 V,amp,phi,K0,C0,H0,D0,Wf=map(r,row)
 D=K0+C0*(q-1)+H0*H
 res=[]
 for x0,x1,c,z in [(0,.3,.135,[(2.5,4)]),(0,.8,.135,[(2.5,4)]),(r(.68)-r(.223607),.8,.19,[(0,1)]),(r(.68)-r(.223607),.8,.19,[(1,2),(2,2.5)]),(0,.3,.135,[(4,6),(6,None)]),(0,.8,.135,[(4,6),(6,None)])]:
  c=r(c)
  Q=(V+(0 if z[0][0]!=4 else r(8.8)*(s-4)))*(1+s)-r(.05)/r(.00288)
  d1=[]
  for dd in map(r,[x0,x1]):
   for tail in ([0] if z[0][0]==0 else [r(.02)*(s-1)**4,r(.11)*s]):
    B=((tail+c*dd**2)*Q-q*(1+s)*dd**2)
    P=(r(.012)+phi)*B+amp**2*Q*((r(.012)+phi)*D-1)
    d1.extend([test([B],z),test([P],z)])
  res.append(max(d1))
 print(amp,phi,res)

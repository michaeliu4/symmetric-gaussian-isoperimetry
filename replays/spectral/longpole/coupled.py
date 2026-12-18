import sympy as S
from math import comb
Q=S.Rational;s,z=S.symbols('s z')
def coeff(p,x):return S.Poly(S.expand(p),x).all_coeffs()[::-1]
def bern(p,x,l,r,N=None):
 a=S.Poly(S.expand(p.subs(x,l+(r-l)*z)),z);N=max(a.degree(),N or 0)
 return min(sum(a.nth(i)*Q(comb(j,i),comb(N,i)) for i in range(j+1)) for j in range(N+1))
def powers(p,x,a):return min(coeff(p.subs(x,z+a),z))
rows=[('.5567','.605','7.8','.1065','.138','.085','.08','.09293','.10488','.35'),('.605','.620','7.6','.112','.142','.085','.08','.09293','.10488','.35'),('.5567','.580','8.3','.105','.12','.16','.157','.08536','.09882','.32'),('.580','.605','7.9','.109','.12','.16','.157','.09139','.10374','.32'),('.605','.620','7.6','.113','.12','.16','.157','.09608','.10845','.32')]
for i,row in enumerate(rows):
 lo,hi,L,gamma,eta,v,target,a1,a2,cut=map(Q,row);B0=Q('2.5');c=Q('2.05');lam=Q('.15');a3=Q('.8');mlo=Q('.047');mhi=6/L**2
 l=L-eta;k=c-eta
 assert eta<1/(L-lo) and k/l>1/(1+(L-lo)**2)
 H=1+a3*s*s;H2=H*H;Qn=a1*H+a2;Q1=a1*H2+a2*(1-a3*s*s)
 signs=[]
 for pressure in (lo,hi):
  r0=pressure/B0;A=2*r0*H2+Q1;B=s*(H2+pressure*Qn*H);C=(r0-lam*v)*H2-Q1+s*s*Qn*H
  D0=4*A*C-B**2;turn=l*B-2*k*A;D1=4*(A+lam*l*l*H2)*(C+lam*k*k*H2)-(B+2*lam*l*k*H2)**2
  vals=[bern(D0,s,0,cut,10),powers(turn,s,cut),bern(D1,s,cut,Q('1.6'),10),powers(D1,s,Q('1.6'))]
  assert min(vals)>0;signs.append([float(t) for t in vals])
 budget=lam*(v-target);loss=[]
 for h in (lo*(1+2*mlo),hi*(1+2*mhi)):
  # A<2sqrt(gamma*h) proves the exact AM-GM loss<budget.
  A=gamma*B0+h/B0-budget
  assert A<=0 or A*A<4*gamma*h
  loss.append(float(gamma*B0+h/B0-2*S.sqrt(gamma*h)))
 print(i+1,'polar',signs,'AMGM max',max(loss),'budget',float(budget),flush=True)

from sympy import Rational as R, symbols, Poly, cancel
from math import comb
def rat(v): return R(str(v))
def controls(p,X,Y):
  n,m=p.degree_list()
  return min(sum(p.nth(k,j)*R(comb(i,k),comb(n,k))*R(comb(t,j),comb(m,j))
            for k in range(i+1) for j in range(t+1)) for i in range(n+1) for t in range(m+1))
def test(row):
  a,b,X,Y=symbols('a b X Y')
  k=row[0]
  a0,a1,w,g,el,z,be,p0,eta,j0,s,u,ga0,dga,dgb,phi=map(rat,row[1:])
  l,p,J0,J1=map(rat,[.3349,.341,.178,.106] if k==9 else [.31766,.3229,.164,.095])
  if a1<=rat(.277): J0,J1=map(rat,[.098,.097] if k==9 else [.088,.082])
  A,K,sg=map(rat,[.28,1.50,.678])
  d=k+6; D=d*a*a+a*b-1; y=a/b;B=a*b;lam=b*b
  ga=ga0+dga*(a-a0)+dgb*(b-l);Z=w/b; C=2*(z+be);kap=1/(2*B*C);P0=4+2*eta
  dh=2*eta**2*phi**2/(K*C*a*a)
  H=dh+4*z-2*B-eta*(B+2*j0)-2*sg*p0/a
  V=-B*dh+eta*(B+j0)**2-2*z*z-P0*a*a
  A1=A+kap*(P0*a*a+2*sg*p0*b)
  L1=J0+(z-B)**2/(2*C*y); E1=(be+B)**2/(2*C*y)
  h=lam*g*Z*(1+u/y)**2-lam*(y-g)*(Z-y)*u**2/y**2/D
  U=1-lam*(g+Z+2*u); E=U-2*lam*(y-g)
  q=lam*(2*y*(1+s)-g)/sg; r=g*(1+s)**2-(y-g)*s*s/D
  D2=K*h-A1+ga*r; L2=K*U-L1-ga; E3=K*E-E1-ga
  S=eta*(2*phi*j0/(j0+p*a1)-phi**2*p*w/(j0+l*a0)**2)
  L2+=lam*kap*S; E3+=lam*kap*S
  P=2*kap*sg*p0*(be+B);Q=kap*sg*p0**2+K*b*g*w*(a+b*u)**2
  X0=1/(b*g)
  E4=E3+lam/sg*(P*X0-Q*X0**2+ga*(g-2*y*(1+s)))
  vals=[]
  for expr in [-a*a*H,a*b*(J1*2*C*y-V),D*b*a*a*D2,D*b*a*a*(D2+el*L2),a*E3,a*b*E4]:
    expr=cancel(expr).subs({a:a0+(a1-a0)*X,b:l+(p-l)*Y})
    q=Poly(expr,X,Y)
    lo=controls(q,X,Y)
    vals.append((q.degree_list(),float(lo),int(lo*10**8)))
  print(k,a0,a1,vals)
  return min(v[1] for v in vals)
rows=[[9,0.277,0.31465,1.03,0.474,0.69,2.90855,2.912,0.27812,1.78679,3.2205,0.52492,0.39694,0.28263,-1.698,-3.892,0.57689],[9,0.268,0.277,0.73,0.484,0.48,2.9937,2.77395,0.18139,1.9267,3.1577,0.3349,0.2553,0.51096,-1.801,-4.774,0.49456],[10,0.268,0.29896,0.953,0.477,0.545,2.9371,2.9203,0.1998,1.8505,3.1751,0.43945,0.35037,0.38212,-1.841,-3.779,0.49694],[10,0.26,0.268,0.67,0.486,0.43,3.0684,2.8433,0.15511,1.9443,3.2004,0.30911,0.24288,0.57372,-1.597,-4.722,0.45482]]
assert min(test(row) for row in rows)>0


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
  a0,a1,w,g,el,z,be,p0,eta,j0,s,u,ga0,dga,dgb=map(rat,row[1:])
  l,p,J0,J1=map(rat,[.3349,.341,.236,.194] if k==9 else [.31766,.3229,.219,.179])
  A,K,sg=map(rat,[.28,1.50,.66])
  d=k+8; D=d*a*a+a*b-1; y=a/b;B=a*b;lam=b*b
  ga=ga0+dga*(a-a0)+dgb*(b-l);Z=w/b; C=2*(z+be);kap=1/(2*B*C);P0=4+2*eta
  H=4*z-2*B-eta*(B+2*j0)-2*sg*p0/a
  V=eta*(B+j0)**2-2*z*z-P0*a*a
  A1=A+kap*(P0*a*a+2*sg*p0*b)
  L1=J0+(z-B)**2/(2*C*y); E1=(be+B)**2/(2*C*y)
  h=lam*g*Z*(1+u/y)**2-lam*(y-g)*(Z-y)*u**2/y**2/D
  U=1-lam*(g+Z+2*u); E=U-2*lam*(y-g)
  q=lam*(2*y*(1+s)-g)/sg; r=g*(1+s)**2-(y-g)*s*s/D
  D2=K*h-A1+ga*r; L2=K*U-L1-ga; E3=K*E-E1-ga
  P=2*kap*sg*p0*(be+B);Q=kap*sg*p0**2+K*b*g*w*(a+b*u)**2
  X0=1/(b*g)
  E4=E3+lam/sg*(P*X0-Q*X0**2+ga*(g-2*y*(1+s)))
  vals=[]
  for expr in [-a*H,b*(J1*2*C*y-V),D*b*a*a*D2,D*b*a*a*(D2+el*L2),a*E3,a*b*E4]:
    expr=cancel(expr).subs({a:a0+(a1-a0)*X,b:l+(p-l)*Y})
    q=Poly(expr,X,Y)
    lo=controls(q,X,Y)
    vals.append((q.degree_list(),float(lo),int(lo*10**8)))
  print(k,a0,a1,vals)
  return min(v[1] for v in vals)
rows=[[9,0.267,0.29556,1.03,0.475,0.71,2.336,2.48,0.275,1.142,3.422,0.863,0.5,0.17,-1.75,-3.79],[9,0.258,0.267,0.77,0.483,0.52,2.182,2.41,0.176,1.206,3.143,0.559,0.397,0.352,-1.54,-4.72],[10,0.26,0.28186,0.96,0.478,0.57,2.434,2.536,0.229,1.243,3.372,0.695,0.5,0.26,-2.3,-4.13],[10,0.2509,0.26,0.735,0.484,0.47,2.294,2.506,0.15,1.29,3.16,0.495,0.367,0.423,-1.37,-5.3]]
assert min(test(row) for row in rows)>0


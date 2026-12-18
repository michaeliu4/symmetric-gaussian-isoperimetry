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
  a0,a1,w,g,el,z,be,rho,eta,j0,s,u,ga0,dga,dgb=map(rat,row[1:])
  l,p,J0,J1=map(rat,[.3349,.341,.236,.195] if k==9 else [.31766,.3229,.218,.179])
  A,K,sg=map(rat,[.28,1.50,.58])
  d=k+10; D=d*a*a+a*b-1; y=a/b;B=a*b;lam=b*b
  ga=ga0+dga*(a-a0)+dgb*(b-l);Z=w/b; C=2*(z+be);F0=sg*(1/rho-1);P0=4+2*F0+2*eta
  H=4*z+B*(F0-2)-eta*(B+2*j0)
  V=eta*(B+j0)**2-2*z*z-P0*a*a
  A1=A+P0*y/(2*C)
  L1=J0+(z-B)**2/(2*C*y); E1=(be+B)**2/(2*C*y); R1=(1-rho)*be**2/(2*C*y)
  h=lam*g*Z*(1+u/y)**2-lam*(y-g)*(Z-y)*u**2/y**2/D
  U=1-lam*(g+Z+2*u); E=U-2*lam*(y-g); F=lam**2*Z*(y+u)**2/(g*sg)
  q=lam*(2*y*(1+s)-g)/sg; r=g*(1+s)**2-(y-g)*s*s/D
  D2=K*h-A1+ga*r; L2=K*U-L1-ga; E3=K*E-E1-ga; E4=K*(E-F)-E1+R1-ga*(1+q)
  vals=[]
  for expr in [-H,b*(J1*2*C*y-V),D*b*a*a*D2,D*b*a*a*(D2+el*L2),a*E3,a*E4]:
    expr=cancel(expr).subs({a:a0+(a1-a0)*X,b:l+(p-l)*Y})
    q=Poly(expr,X,Y)
    lo=controls(q,X,Y)
    vals.append((q.degree_list(),float(lo),int(lo*10**8)))
  print(k,a0,a1,vals)
  return min(v[1] for v in vals)
rows=[[9,0.26,0.281,1.01,0.476,0.7,2.905,3.094,0.372,1.627,3.502,1.49,0.275,0.158,-1.22,-2.62],[9,0.246,0.26,0.85,0.482,0.582,2.746,3.002,0.443,1.618,3.322,0.712,0.391,0.204,-1.9,-4.09],[10,0.254,0.272,0.96,0.478,0.59,3.173,3.279,0.38,1.695,3.68,1.182,0.408,0.165,-1.22,-3.16],[10,0.24,0.254,0.81,0.484,0.52,2.816,3.035,0.472,1.65,3.346,0.625,0.376,0.284,-2.35,-4]]
assert min(test(row) for row in rows)>0


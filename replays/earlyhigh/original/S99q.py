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
  l,p,J0,J1=map(rat,[.3349,.341,.238,.195] if k==9 else [.31766,.3229,.221,.179])
  A,K,sg=map(rat,[.28,1.50,.678 if k==9 else .66])
  d=k+7; D=d*a*a+a*b-1; y=a/b;B=a*b;lam=b*b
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
rows=[[9,0.272,0.3047,1.03,0.474,0.73,2.602,2.735,0.279,1.649,3.148,0.676,0.48,0.25,-2.14,-4,0.605],[9,0.2622,0.272,0.755,0.483,0.52,2.431,2.668,0.1653,1.677,2.95,0.423,0.315,0.4525,-1.74,-5.25,0.499],[10,0.264,0.2901,0.953,0.477,0.58,2.652,2.759,0.222,1.701,3.129,0.551,0.425,0.354,-1.98,-3.91,0.531],[10,0.2541,0.264,0.7,0.484,0.47,2.5278,2.7623,0.14184,1.6999,3.0168,0.3685,0.2833,0.5216,-1.538,-4.95,0.4571]]
assert min(test(row) for row in rows)>0


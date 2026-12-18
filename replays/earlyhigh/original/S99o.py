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
  l,p,J0,J1=map(rat,[.3349,.341,.236,.194] if k==9 else [.31766,.3229,.218,.178])
  A,K,sg=map(rat,[.28,1.50,.66])
  d=k+9; D=d*a*a+a*b-1; y=a/b;B=a*b;lam=b*b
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
rows=[[9,0.27,0.28723,1.005,0.475,0.67,2.993,3.177,0.401,1.62,3.623,1.413,0.305,0.153,-1.16,-2.81],[9,0.258,0.27,0.86,0.481,0.55,2.895,3.123,0.452,1.625,3.49,0.8,0.421,0.184,-1.38,-4.18],[9,0.2515,0.258,0.719,0.485,0.49,2.7056,2.9742,0.5068,1.5974,3.3101,0.6243,0.3642,0.2959,-1.57,-3.81],[10,0.254,0.27435,0.936,0.478,0.55,3.078,3.263,0.453,1.664,3.632,0.779,0.44,0.188,-1.11,-4.34],[10,0.2452,0.254,0.72,0.485,0.47,2.79,3.032,0.534,1.628,3.3555,0.549,0.35,0.35,-2.35,-3.8]]
assert min(test(row) for row in rows)>0


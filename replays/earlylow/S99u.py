from sympy.polys.fields import field
from sympy import QQ
R=QQ
from math import comb
def rat(v): from fractions import Fraction; return R.convert(Fraction(str(v)))
def controls(p,X,Y):
  n,m=p.degrees()
  return min(sum(p.get((k,j),R(0))*R(comb(i,k),comb(n,k))*R(comb(t,j),comb(m,j))
            for k in range(i+1) for j in range(t+1)) for i in range(n+1) for t in range(m+1))
def test(row):
  F,X,Y=field('X,Y',QQ)
  k=row[0]
  a0,a1,w,g,el,A,c,J0,J1,z,be,p0,eta,s,u,ga0,dga,dgb,phi,q0,j=map(rat,row[1:])
  l,p,sg=map(rat,[.3349,.341,.684] if k==9 else [.31766,.3229,.678])
  K=rat(1.50 if c==1 else 1.991)
  a=a0+(a1-a0)*X;b=l+(p-l)*Y;d=k+5; D=d*a*a+a*b-1; y=a/b;B=a*b;lam=b*b
  ga=ga0+dga*(a-a0)+dgb*(b-l);Z=w/b; C=2*(z+be);kap=c/(2*B*C);P0=4+2*eta
  xi=2*c*eta*phi/(K*C*a*a);dh=K*y*xi**2/(4*kap)
  ps=eta*phi/(B+j)
  ze=sg*q0*a*(B+j)/(j*(B+j)+2*a*a)
  chi=kap*lam*ps*(ps+22*ze)/eta
  gain=lam*(K*y*xi/2-2*kap*ps*B)-chi
  H=dh+4*z-2*B-eta*(B+2*j)-2*sg*p0/a+2*ze*j/a
  V=-B*dh+eta*(B+j)**2-2*z*z-P0*a*a+4*ze*a
  A1=A+kap*(P0*a*a+2*sg*p0*b-4*ze*a+rat(4.48)*(ze**2+ps*ze/22)/eta)
  L1=J0+kap*lam*((z-B)**2-2*ze*j/b); E1=kap*lam*((be+B)**2-2*ze*j/b)
  h=lam*g*Z*(1+u/y)**2-lam*(y-g)*(Z-y)*u**2/y**2/D
  U=1-lam*(g+Z+2*u); E=U-2*lam*(y-g)
  r=g*(1+s)**2-(y-g)*s*s/D
  D2=(K+chi)*h-A1+ga*r; L2=(K+chi)*U-L1-ga+gain; E3=K*E+chi*U-E1-ga+gain
  P=2*kap*sg*p0*(be+B+q0);Q=kap*sg*p0**2+(K+chi)*b*g*w*(a+b*u)**2
  X0=1/(b*g)
  E4=E3+lam/sg*(P*X0-Q*X0**2+ga*(g-2*y*(1+s))-kap*sg*q0*(2*be+q0)-2*kap*ze*((2-j)*a+b*g*j))
  ellp=2*(ga+sg*K)/b-2*kap*ze*j
  al=w*w/(4-b*b)
  Zt=4*(1+al)*Q*ellp/X0-(P-(1-al)*Q*X0)**2
  vals=[]
  M=j*(B+j)+2*a*a
  N=M*M*(B+j)**2
  for expr in [-M*a*a*H,M*a*b*(J1*2*C*y/c-V),N*D*b*a**3*D2,N*D*b*a**3*(D2+el*L2),N*a*E3,N*a*b*E4,a*a*b**4*N**2*(4-b*b)**2*Zt]:
    assert expr.denom.degrees()==(0,0),expr.denom
    q=expr.numer.quo_ground(expr.denom[(0,0)])
    lo=controls(q,X,Y)
    vals.append((q.degrees(),float(lo),int(lo*10**8)))
  print(k,a0,a1,vals)
  return min(v[1] for v in vals)
rows=[[9,0.286,0.3257,1.047,0.475,0.73,0.28,1,0.18,0.108,2.9082,2.87421,0.56617,2.04989,0.47919,0.37957,0.37273,-2.25604,-4.02402,0.51524,1.61644,2.99733],[9,0.275,0.286,0.755,0.483,0.49,0.275,1.5,0.062,0.027,3.10786,2.71985,0.36317,2.25252,0.26692,0.22227,0.73271,-2.3423,-6.28887,0.37201,1.23221,2.90663],[10,0.276,0.3088,0.975,0.478,0.57,0.28,1,0.166,0.098,2.91378,2.86505,0.44647,2.08229,0.38125,0.32525,0.46688,-2.03907,-4.04864,0.45229,1.41909,2.96563],[10,0.266,0.276,0.72,0.484,0.45,0.275,1.5,0.054,0.017,3.17278,2.80097,0.30125,2.22476,0.24348,0.21025,0.78136,-2.13324,-5.06593,0.34669,1.05474,2.98237]]
assert min(test(row) for row in rows)>0

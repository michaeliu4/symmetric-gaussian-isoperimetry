"""Independent G071 normal-angle triangle reconstruction from G070 formulas.
All assertions rational; no original verifier import. Reusable functions below.
"""
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from fractions import Fraction
from math import factorial,comb,prod
from pathlib import Path
import re
R,x,v=ring('x,v',QQ)
def q(a):
 f=Fraction(str(a));return QQ(f.numerator,f.denominator)
def rectmin(p,lx,hx,lv,hv,nx,nv):
 p=p.compose({x:q(lx)+(q(hx)-q(lx))*x,v:q(lv)+(q(hv)-q(lv))*v})
 assert max((a for (a,b) in p),default=0)<=nx and max((b for(a,b) in p),default=0)<=nv
 den,pp=p.clear_denoms();den=int(den)*factorial(nx)*factorial(nv)
 wx=[[factorial(i)//factorial(i-j)*factorial(nx-j) for j in range(i+1)] for i in range(nx+1)]
 wv=[[factorial(i)//factorial(i-j)*factorial(nv-j) for j in range(i+1)] for i in range(nv+1)]
 mid=[[sum(int(c)*wx[i][a] for (a,b),c in pp.items() if a<=i and b==j) for j in range(nv+1)] for i in range(nx+1)]
 nums=[sum(mid[i][j]*wv[k][j] for j in range(k+1)) for i in range(nx+1) for k in range(nv+1)]
 return Fraction(min(nums),den)
def shift(p,nx,nv):
 assert all(a+nx>=0 and b+nv>=0 for(a,b) in p)
 return R.from_dict({(a+nx,b+nv):c for(a,b),c in p.items()})
def triangle(R0,A,H,b,p,mfac=Fraction(6,5)):
 """Return Pplus(x,v), Pminus(y,w) per G070. Inputs scalar exact QQ."""
 cc=list(map(q,[1,Fraction(1,6),Fraction(3,40),Fraction(5,112),Fraction(35,1152),Fraction(63,2816)]))
 M=sum((R0*R0*x)**i/prod(range(1,2*i+2,2)) for i in range(8))+q(mfac)*(R0*R0*x)**8/prod(range(1,18,2))
 P=R0*R0+v*v-R0*v*(b+p*M)
 for i,ai in enumerate(A,1):P+=ai*(x**i*(R0*R0-b*R0*v+(2*i+1)*v*v)-(2*i+1)*x**(i-1))
 def T(j):
  n=2*j+1
  return sum(cl*v**(2*ell+1)*x**(j+ell-1)*(q(n*(n-1))/(R0*R0)*(1-x*v*v)-n*x*(1-b*v/R0)) for ell,cl in enumerate(cc))
 for j,hj in enumerate(H,1):P+=hj*(T(j)-T(6))
 terms={}
 for(i,j),c in P.items():
  assert 2*i+2-j>=0
  key=(i,2*i+2-j);terms[key]=terms.get(key,QQ.zero)+c
 return P,R.from_dict(terms)
def univariates(R0,A,H):
 au=1+sum(ai*x**i for i,ai in enumerate(A,1));ap=1+sum((2*i+1)*ai*x**i for i,ai in enumerate(A,1))
 gap=R0*R0+sum(ai*(R0*R0*x**i-(2*i+1)*x**(i-1)) for i,ai in enumerate(A,1))
 ht=sum(hj*(x**j-x**6) for j,hj in enumerate(H,1))
 hp=sum(hj/R0*((2*j+1)*x**(j-1)-13*x**5) for j,hj in enumerate(H,1))
 hpp=sum(hj/(R0*R0)*((2*j+1)*(2*j)*x**(j-1)-156*x**5) for j,hj in enumerate(H,1))
 hpos=sum(hj*sum(x**i for i in range(j-1,5)) for j,hj in enumerate(H,1))
 return au,ap,gap,ht,hp,hpp,hpos


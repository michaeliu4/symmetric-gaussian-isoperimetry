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
def triangle(R0,A,H,b,p):
 """Return Pplus(x,v), Pminus(y,w) per G070. Inputs scalar exact QQ."""
 cc=list(map(q,[1,Fraction(1,6),Fraction(3,40),Fraction(5,112),Fraction(35,1152),Fraction(63,2816)]))
 M=sum((R0*R0*x)**i/prod(range(1,2*i+2,2)) for i in range(8))+q(Fraction(6,5))*(R0*R0*x)**8/prod(range(1,18,2))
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

def run():
 s=Path('../../src/G071-DISK-ARC-SHORT-SUPPORT-TO-THE-LOWER-KNOT.md').read_text();rows=[]
 for line in s.splitlines():
  if re.match(r'^0\.7',line):
   aa,hh=line.split('|');aa=aa.split();rows.append((aa[:3],list(map(q,aa[3:])),list(map(q,hh.split()))))
 assert len(rows)==12,len(rows)
 for meta,A,H in rows:
  b,R0,eps=map(q,meta);A=[a/10**6 for a in A];H=[h/10**6 for h in H];u=univariates(R0,A,H)
  # Bounds (70.2), with G071 replacements. Non-strict where equality at 0.
  bounds=[1,q('.80'),q('.94'),0,0,0,0]
  tests=[u[0]-1,u[1]-q('.80'),u[2]-q('.94'),q('.025')-u[3],q('.176')-u[4],q('.176')+u[4],q('.26')-u[5]]
  for p0 in tests:
   for l,h in [(0,Fraction(1,2)),(Fraction(1,2),1)]:assert rectmin(p0,l,h,0,1,11,0)>=0,meta
  hmargin=rectmin(u[6],0,1,0,1,8,0);assert hmargin>Fraction(str(eps)),(meta,'h',float(hmargin))
  bps=[(b,q('.78923'))] if b!=q('.77') else [(q('.748'),q('.78923')),(q('.77'),q('.77124'))]
  mins=[]
  for bb,pp in bps:
   pplus,pminus=triangle(R0,A,H,bb,pp)
   vals=[]
   for l,h in [(0,Fraction(1,2)),(Fraction(1,2),1)]:
    for lv,hv in [(0,q('.94')),(q('.94'),1)]:vals.append(rectmin(pplus,l,h,lv,hv,11,13))
    vals.append(rectmin(pminus,l,h,0,1,11,21))
   assert min(vals)>Fraction(str(eps)),(meta,str(bb),float(min(vals)),str(eps))
   mins.append(float(min(vals)))
  print('G071',meta,'h',float(hmargin),'triangles',mins,flush=True)
 # Worst unfavorable-sector mixed term: positive definite quadratic.
 cross=q('.60')*q('1.41')-q('1.34')*(q('.26')+q('.176')*(q('1.675')+q('.77')))-q('.025')*55
 assert cross*cross<4*q('.94')*q('.80')
 print('G071 negative-sector cross',float(cross),'positive determinant',float(4*q('.94')*q('.80')-cross*cross),flush=True)
 print('G071 PASS',flush=True)
if __name__=='__main__':run()

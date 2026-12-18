"""Reconstruct the actual V229/V230 scalar inputs, not their later k13 values."""
import ast
from pathlib import Path
from fractions import Fraction as Q
from math import comb
import sympy as S
# Reuse only reviewed exact polynomial/moment primitives, no original run calls.
tree=ast.parse(Path('R308.py').read_text())
tree.body=[v for v in tree.body if isinstance(v,(ast.Import,ast.ImportFrom,ast.FunctionDef)) or isinstance(v,ast.Assign)]
ns={};exec(compile(tree,'R308-primitives','exec'),ns)
ns['dens'](.229,.26824,.022,.34)
for args in [(.14,.229,.982,.131),(.17,.210,.977,.130),(.203,.209,.973,.128),(.17,.212,.977,.130),(.19,.212,.975,.130)]:
 ns['run'](*args,p=.26824,U=.2714,c=.26711,g=.246)

def refl(row):
 tag,d0,F,G,ell,hs,Bm,Bp,tp,C,hc,A,u,lrat=row
 d0,F,G,ell,hs,Bm,Bp,tp,C,hc,A,u,lrat=map(Q,[d0,F,G,ell,hs,Bm,Bp,tp,C,hc,A,u,lrat])
 b,U=Q('.26824'),Q('.2714');om=Q(6);gam=Q('.034');nu=Q('.42');mm=Q('.926');rho=Q('.85');tau=Q('.93');Delta=Q('.0008');calF=Q('1.67')
 N=1-u*(1-ell);j=2*N*N-(2*N-1)**2/Q('1.66')
 xi=U*F/(u*(1-Bp));r=C/(4*om*A);h=U*hc/(4*om*A)+U*U*hs/xi
 z0=(h+U*nu*N)**2/(4*r);k0=1-u*(2-ell)
 J=(k0-r)*Bp+A*U*U*(om*N*N-1-tau)+U*U*G/xi+h*tp+z0-gam
 alpha=(1-r)*Bm*mm*mm+A*b*b*(om*j-calF)+2*z0-gam*(2+rho)*tp*tp
 beta=2*r*Bp*tp+2*h+U*nu*(2*N-1)+2*gam*(1+rho)*tp
 eps=r*(2-Bp)-gam*rho
 M=A+(A*tau+gam/(b*b))*Delta
 assert k0>r and om*N*N>1+tau and om*j>calF and eps>0
 assert alpha-beta*beta/(4*eps)>0 and J>0 and r+u-1+lrat*J<0
 print('V230',tag,'square,netT,price',float(alpha-beta*beta/(4*eps)),float(r+u-1+lrat*J),float(xi*M/d0))
for row in [
 ['I','.1362','.1033','.1701','.332','.131','.0375','.0622','.982','3.30','.732','.295','.280','.93'],
 ['II','.1371','.1005','.169','.290','.130','.0455','.0576','.977','3.26','.678','.291','.280','.93'],
 ['III','.1371','.0987','.169','.277','.130','.050','.0576','.975','3.26','.647','.288','.294','.835']]:refl(row)

# R156 scalar concavity series: j=0,1 vanish and j=2..5 are positive.
for j in range(6):
 co=Q(2*(j+1)*(j-6),9*(j+3)*(j+4))+sum(Q(2,(i+2)*(i+3))*Q(2,(j-i+2)*(j-i+3)) for i in range(j+1))
 assert co==0 if j<2 else co>0
 print('R156 series',j,str(co))
# R240 exact directional sign on the entire interval, avoiding a sampled graph.
b=S.symbols('b');R=S.Rational
for g,kap in [(1-b*b,3-b),(R(1,2),3-R('1.90')*b)]:
 LL=1+R('.245')*b;dd=1+R('.514')*b;MM=1+(R('.257')+R('1.004')*g)*b
 p=S.Poly(S.cancel((LL*dd*MM-(R(1,6)+kap/2)*R('.88623')*b*dd*MM-kap*(1-g*b*b)*LL*(MM/3-R('.22155')*g*b))/b),b)
 nn=p.degree();cc=[p.nth(i)*R('.38')**i for i in range(nn+1)]
 controls=[sum(cc[i]*R(comb(j,i),comb(nn,i)) for i in range(j+1)) for j in range(nn+1)]
 assert min(controls)>0
 print('R240 degree and min Bernstein',nn,float(min(controls)))
print('EXTERIOR AND PRESSURE-DERIVATIVE TESTS PASSED')

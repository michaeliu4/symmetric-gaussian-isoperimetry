"""Check essential negative quadratic coefficients and reciprocal scalar potentials."""
import ast
from pathlib import Path
from fractions import Fraction as F
p=Path(__file__).parent
class Returns(ast.NodeTransformer):
 def visit_Return(self,node):return ast.copy_location(ast.Return(ast.Name('ca',ast.Load())),node)
for name in ['G305','G308','G309','G310']:
 txt=(p/(name+'-replay.py')).read_text().split('def check(')[0];tree=ast.parse(txt);tree=Returns().visit(tree);ast.fix_missing_locations(tree);ns={};exec(compile(tree,name,'exec'),ns);fn=ns['poly']
 if name=='G305':args=[(r,0,0,0) for r in [0,1]];top=F('.45')
 elif name=='G308':args=[(0,0,0)];top=F('.49')
 elif name=='G309':args=[(2,0,0)];top=F('.47')
 else:args=[(i,0,0) for i in [0,2]];top=F('.26')
 for arg in args:
  values=[fn(z,*arg) for z in [F(0),top]];assert max(values)<0
  print(name,arg,'Ca endpoints',*[float(v) for v in values])
# m(D) majorizes reciprocal potential at both D endpoints; difference is concave.
for B,D,m0,slope in [('.0324','.2025','.509','.29'),('.04','.2401','.513','.29'),('.0484','.221','.513','.30')]:
 B,D,m0,slope=map(F,[B,D,m0,slope])
 for d in [F(0),D]:assert m0+slope*d>1/(2-B-d)
 print('reciprocal m endpoints passed',float(B),float(D))
# For the |P| coefficient, quadratic A*(h+x^2)-(h+x) is strictly positive for all x.
for c,bar,h in [('.69','1.7676','.9676'),('.72','1.72','.96'),('.72','1.72','.9516')]:
 c,bar,h=map(F,[c,bar,h]);A=c*bar;constant=A*h-h
 assert constant-1/(4*A)>0
 print('reciprocal Lipschitz all-x margin',float(constant-1/(4*A)))
print('All shear quadratic signs and reciprocal potential scalar bounds passed exactly.')

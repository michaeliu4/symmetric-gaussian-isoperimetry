import ast, pathlib
root=pathlib.Path(__file__).resolve().parent
src=root.parent.parent/'src'
files=[f'S98zzz{v}.py' for v in 'bcdefghijkl']+[f'V{v}.py' for v in [188,189,191,193,195,197,199,201,203,205,207,209]]
class Exact(ast.NodeTransformer):
 def visit_ImportFrom(self,node):
  if node.module=='fractions':
   assert all(v.name=='Fraction' for v in node.names)
   return ast.ImportFrom(module='exact_backend',names=[ast.alias(name='Q',asname=v.asname or 'Fraction') for v in node.names],level=0)
  return node
 def visit_BinOp(self,node):
  self.generic_visit(node)
  if isinstance(node.op,ast.Div):
   return ast.Call(func=ast.Name(id='_audit_divide',ctx=ast.Load()),args=[node.left,node.right],keywords=[])
  return node
for name in files:
 p=root/name
 if not p.exists():p.write_bytes((src/name).read_bytes())
 tree=Exact().visit(ast.parse(p.read_text()));ast.fix_missing_locations(tree)
 (root/(p.stem+'-exact.py')).write_text('from exact_backend import divide as _audit_divide\n'+ast.unparse(tree)+'\n')
print('Prepared',len(files),'exact copies; originals preserved')

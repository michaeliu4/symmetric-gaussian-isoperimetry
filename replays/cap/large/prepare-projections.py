import ast
from pathlib import Path
root=Path(__file__).resolve().parent;src=root.parents[2]/'src'
class Exact(ast.NodeTransformer):
    def visit_ImportFrom(self,node):
        if node.module=='fractions':
            assert all(v.name=='Fraction' for v in node.names)
            return ast.ImportFrom(module='projection_backend',names=[ast.alias(name='Q',asname=v.asname or 'Fraction') for v in node.names],level=0)
        return node
    def visit_BinOp(self,node):
        self.generic_visit(node)
        if isinstance(node.op,ast.Div):return ast.Call(func=ast.Name(id='_audit_divide',ctx=ast.Load()),args=[node.left,node.right],keywords=[])
        return node
for n in ['R291.py','R293.py','R293b.py','R293c.py','R293d.py','R292K.py']:
    tree=Exact().visit(ast.parse((src/n).read_text()));ast.fix_missing_locations(tree)
    (root/(n[:-3]+'-flint.py')).write_text('from projection_backend import divide as _audit_divide\n'+ast.unparse(tree)+'\n')

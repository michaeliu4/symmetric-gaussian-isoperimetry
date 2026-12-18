"""Replay only exact spectral prices, preserving archived radial code unexecuted.
Remove only the top-level run(ROWS) or __main__ driver with AST, then call
the archive's documented run(ROWS, radial=False). No proof assertions removed.
"""
import ast, pathlib, sys
for name in sys.argv[1:]:
    print('FILE',name,flush=True)
    path=pathlib.Path(name)
    tree=ast.parse(path.read_text(),filename=name)
    body=[]
    for node in tree.body:
        if isinstance(node,ast.Expr) and isinstance(node.value,ast.Call) and isinstance(node.value.func,ast.Name) and node.value.func.id=='run':
            continue
        if isinstance(node,ast.If) and '__name__' in ast.unparse(node.test):
            continue
        body.append(node)
    tree.body=body
    ns={'__name__':'outer_spectral_audit','__file__':str(path.resolve())}
    exec(compile(tree,name,'exec'),ns)
    ns['run'](ns['ROWS'],radial=False)
    print('COMPLETED',name,len(ns['ROWS']),'spectral rows',flush=True)

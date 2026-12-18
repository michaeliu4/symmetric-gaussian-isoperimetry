"""Recompute selected exceptional rows in rational arithmetic.
Only finite spot checks. The full claims use the complete replays.
"""
import ast
from pathlib import Path
from fractions import Fraction
for i,name in [(3,'V242-exact'),(36,'V219'),(362,'V222a'),(174,'V222b'),
               (597,'V225a'),(32,'V225b')]:
    if name=='V242-exact':
        base=Path('replays/tie14')
        path=base/(name+'.py')
        log=base/(name+'.py.log')
    else:
        base=Path('replays/tie15')
        path=base/'portable'/(name+'.py')
        log=base/(name+('.complete.out' if name=='V225a' else '.py.repaired.out'))
    tree=ast.parse(path.read_text())
    assert isinstance(tree.body[-1],ast.For)
    ns={}
    exec(compile(ast.Module(tree.body[:-1],[]),str(path),'exec'),ns)
    q=ns['q']
    k,r=divmod(i,len(ns['cuts'])-1)
    a,b,p,t,u,v,j=ns['rows'][k]
    m,M=ns['cuts'][r:r+2]
    leaves,depth,A,H=ns['run'](*map(q,[a,b,p,t,m,M,u,v,j]))
    assert min(A,H)>q('.00001') and not any(isinstance(x,float) for x in (A,H))
    record=log.read_text().splitlines()[i].split()
    assert (q(p),q(m),leaves,depth)==(q(record[0]),q(record[1]),int(record[2]),int(record[3]))
    # The stored display comparison is ancillary to the exact sign above.
    assert float(A)==float(record[4]) and float(H)==float(record[5])
    print(name,'row (1-based)',i+1,leaves,'leaves, depth',depth,'exact minima',A,H,flush=True)

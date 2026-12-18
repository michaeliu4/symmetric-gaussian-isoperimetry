"""Exact coverage of physical (L,p) rectangles, incl. nonuniform support joins."""
from fractions import Fraction as F
from pathlib import Path
import ast
q=lambda x:F(str(x))
def rows(name):
    tree=ast.parse(Path(name).read_text())
    return [tuple(map(q,r[:4])) for n in tree.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='rows' for t in n.targets) for r in ast.literal_eval(n.value)]
def check(name,C,rects):
    C=q(C);Ls=sorted(set(x for a,b,c,d in rects for x in (a,b)));Ps=sorted(set(x for a,b,c,d in rects for x in (c,d)))
    count=0
    # Cartesian decomposition; every point cell is tested as well as each open interval.
    def cells(A):
        return [(x,x) for x in A]+list(zip(A,A[1:]))
    for l,h in cells(Ls):
      for p,P in cells(Ps):
        # Any physical point in this cell? Closure bound suffices conservatively.
        if p*p>C+h:continue
        x,y=(l+h)/2,(p+P)/2
        inside=any(a<=x<=b and c<=y<=d for a,b,c,d in rects)
        if not inside:
            # If only a physical equality on an excluded edge is possible, endpoint cells handle it.
            if l<h or p<P:
                if p*p==C+h:continue
            raise AssertionError((name,l,h,p,P))
        count+=1
    print(name,'physical grid cells',count,'closed joins passed',flush=True)
check('n16-20','1.20',rows('V219.py')+list(map(lambda z:tuple(map(q,z)),[[-.28,0,.83,1.348],[0,.35,.83,1.348],[.35,.50,1.015,1.15]])))
check('n21-25','1.284',rows('V222a.py')+rows('V222b.py')+list(map(lambda z:tuple(map(q,z)),[[-.20,0,.83,1.375],[0,.28,.83,1.375],[.28,.50,1.015,1.15]])))
check('n26-29','1.326',rows('V225a.py')+rows('V225b.py')+list(map(lambda z:tuple(map(q,z)),[[-.12,0,.83,1.375],[0,.24,.83,1.375],[.24,.50,1.015,1.15],[-.91,-.40,.65,1.10],[-.40,-.12,.72,1.10]])))

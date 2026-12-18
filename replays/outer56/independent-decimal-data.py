"""Check that every floating literal in contact ROWS round-trips to the same rational decimal."""
from pathlib import Path
from fractions import Fraction as F
import ast,json
p=Path(__file__).resolve().parent;count=0
for name in json.loads((p/'queue.json').read_text())[5:]:
    path=p/'originals'/name
    if not path.exists():path=p/name
    source=path.read_text();tree=ast.parse(source)
    rows=next(x for x in tree.body if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id in ('ROWS','rows') for t in x.targets))
    for x in ast.walk(rows.value):
        if isinstance(x,ast.Constant) and isinstance(x.value,float):
            raw=ast.get_source_segment(source,x)
            assert F(raw)==F(str(x.value)),(name,raw,str(x.value))
            count+=1
print(count,'decimal literals have exactly the same rational value after the original str(float) conversion.')

# Exact FLINT execution wrapper; original formulas and all assertions retained.
from pathlib import Path
from flint_adapter34 import module
import io,contextlib,json
p=Path(__file__).resolve().parent
g=module(p/'G088-rational-sign-replay.py')
s=io.StringIO()
with contextlib.redirect_stdout(s):
 assert not g['verify'](*g['ROWS'][0])
observed=s.getvalue().strip()
expected=(p/'G088-rational-sign-replay.py.out').read_text().splitlines()[0]
assert observed==expected,(observed,expected)
(p/'flint-overlap-validation.json').write_text(json.dumps(dict(source='G088 row 0',expected=expected,observed=observed,identical=True),indent=2))
print('FLINT overlap validation: exact same G088 row 0 diagnostic output',flush=True)
g=module(p/'G090-rational-sign-replay.original.py')
for row in g['ROWS']:assert not g['verify'](*row)

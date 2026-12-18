# Exact FLINT execution wrapper; original formulas and all assertions retained.
from pathlib import Path
from flint_adapter34 import module
import io,contextlib,json
p=Path(__file__).resolve().parent
g=module(p/'V067-rational-sign-replay.original.py')
for row in g['ROWS']:g['check'](*row)
for row in g['ROWS']:assert not g['verify'](*row[:-1])

"""Determine whether an unmodified Fraction script accepts a float-valued sign.
No geometric inference is made by this diagnostic; stop at its first such leaf.
"""
from pathlib import Path
name='V188.py'
s=Path(name).read_text()
s=s.replace('if A>q(.0001) and J>q(.0001):return 1,dep,A,J',"if A>q(.0001) and J>q(.0001):\n  if isinstance(A,float) or isinstance(J,float):\n   print('FLOAT ACCEPTED',tuple(map(str,(a,b,p,t,U,V))),type(A).__name__,type(J).__name__,repr(J),flush=True); raise SystemExit(0)\n  return 1,dep,A,J")
assert 'FLOAT ACCEPTED' in s
exec(compile(s,name,'exec'))
print('No float acceptance found in this script')

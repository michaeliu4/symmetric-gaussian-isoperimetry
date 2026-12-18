#!/usr/bin/env python3
"""Generate the three locally corrected reciprocal-tail checks from the archived sources."""
from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256
import json

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p/'src/T208.cpp').is_file() and (p/'replays').is_dir())
TARGETS = ('T208', 'T209', 'T210')
OLD = 'hgap=.89*h-(1.28-.35*2.65*(1-.125*2.65))'
NEW = 'hgap=.89*h-(R(1.28)-R(.35)*R(2.65)*(1-R(.125)*R(2.65)))'
def digest(b):
    return sha256(b).hexdigest()

def generate():
    x = Q('1.28')-Q('.35')*Q('2.65')*(1-Q('.125')*Q('2.65'))
    assert x == Q(42223,64000) and x*10**8 == Q(131946875,2)
    # Even either side of the half-grid tie misses the right value in Q32.
    for k in (65973437,65973438):
        lo = (2**32*k-99999999)//10**8
        hi = (2**32*k+99999999)//10**8
        assert not lo <= 2**32*x <= hi
    out = HERE/'corrected'
    out.mkdir(exist_ok=True)
    info = {}
    for name in TARGETS:
        raw = (ROOT/'src'/(name+'.cpp')).read_bytes()
        assert raw.count(OLD.encode()) == 1
        fixed = raw.replace(OLD.encode(),NEW.encode())
        info[name] = dict(original_sha256=digest(raw),corrected_sha256=digest(fixed),
                          line=raw[:raw.index(OLD.encode())].count(b'\n')+1)
        (out/(name+'.cpp')).write_bytes(fixed)
    (out/'changes.json').write_text(json.dumps(info,indent=2)+'\n')
    return info
if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Do not use optimized Python')
    print(json.dumps(generate(),indent=2))

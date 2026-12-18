#!/usr/bin/env python3
"""Compare printed root tables and check the exceptional-sector cover."""
import hashlib
import re
import sys
from fractions import Fraction as Q
from pathlib import Path
from check import PINS, extract, require

# Source assumptions from S98zzzk/l and V207/209, in order:
# lower support, D_* cap, B extremes, L floor, start of the third sector,
# support caps at L <= -.24, .50, .82, 1.20, epsilon cap.
DATA = {
    "V207": ".271 .267 1.1396 1.25 -1.194 .32 1.014 1.33 1.447 1.58 .04845",
    "V209": ".264 .284 1.1537 1.271 -1.215 .29 1.023 1.337 1.451 1.58 .04727",
}


def cover(rows, box):
    """Every closed subrectangle cut by table endpoints must lie in some row."""
    def intervals(i):
        lo, hi = box[i:i+2]
        require(lo < hi, box)
        cuts = sorted({lo, hi} | {x for r in rows for x in r[i:i+2] if lo < x < hi})
        return list(zip(cuts, cuts[1:]))

    checked = 0
    for a, b in intervals(0):
        for p, t in intervals(2):
            require(any(l <= a and b <= u and i <= p and t <= j
                        for l, u, i, j, *_ in rows), ("uncovered", a, b, p, t))
            checked += 1
    return checked


def verify(root, name):
    raw = (root / "replays/tie16" / (name + ".py")).read_bytes()
    require(hashlib.sha256(raw).hexdigest() == PINS[name], "source digest")
    bases, _, _ = extract(raw.decode())
    note = (root / "src" / (name + ".md")).read_text()
    table = note.split(r"\begin{array}{rrrr|rrr}")[1].split(r"\end{array}")[0]
    rows = [tuple(map(Q, s.split("&"))) for s in table.split(chr(92)*2) if s.strip()]
    cut_text = re.split("ratio cuts", note, flags=re.I)[1].split(r"\(")[1].split(r"\)")[0]
    cuts = list(map(Q, cut_text.split(",")))
    require(len(rows) == 37 and len(cuts) == 11, "table dimensions")
    require(bases == [(*row[:4], m, M, *row[4:]) for row in rows
                      for m, M in zip(cuts, cuts[1:])], "source/table disagreement")
    p, d, m, M, low, mid, neg, half, upper, top, eps = map(Q, DATA[name].split())
    require((cuts[0], cuts[-1]) == (m, M), "B endpoints")
    # D >= 0 gives p^2 <= 1 + D_* + L. Round each outer endpoint outwards.
    require(p*p-1-d >= low, "L floor")
    for L, cap in zip(map(Q, "-.24 .50 .82 1.20".split()), (neg, half, upper, top)):
        require(1+d+L <= cap*cap, ("support cap", L))
    require(1+M*low/4 > 0 and 2/eps-M/p > 0, "r and F")
    # The fifth sector is split at L=.82. Each listed p ceiling is adequate
    # by the preceding inequalities, or is part of the sector definition.
    sectors = [
        (low, Q("1.20"), p, Q(".83")),
        (low, Q("-.24"), p, neg),
        (mid, Q("1.20"), p, Q("1.015")),
        (Q(".38"), Q(".50"), Q("1.15"), half),
        (Q(".50"), Q(".82"), p, upper),
        (Q(".82"), Q("1.20"), p, top),
    ]
    print(name, "PASS printed table and all", len(bases), "roots, closed cells per region",
          [cover(rows, s) for s in sectors])


if __name__ == "__main__":
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[3]
    for name in PINS:
        verify(root, name)

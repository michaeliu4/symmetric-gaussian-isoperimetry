# Rank 16, effective dimensions 26 and 27

Run from the full-audit directory with Python 3.12 or later.

```sh
python3 -B release/checks/split/sectors.py && python3 -B release/checks/split/check.py
```

Both scripts are read-only. Use `check.py --gmp` for faster exact arithmetic if
gmpy2 is installed. The saved sign run used CPython 3.12 and gmpy2 2.3.2.
The default uses Python's Fraction throughout. For a relocated check, pass
the directory containing `src/` and `replays/` to sectors.py and the
`replays/tie16/` directory itself to check.py.

## What is checked

* `sectors.py` matches the printed §3 arrays and §2 ratio cuts in
  `src/V207.md` and `src/V209.md` to the primary Python files. It assumes the
  pressure ranges, support floors, epsilon and D_* caps from S98zzzk/l.
  Since D = 1 + D_* + L − p² ≥ 0, these imply the rounded L floors and
  support ceilings, which the script checks with rational comparisons.
  It splits the fifth sector at L = .82 to use its two support ceilings.
  In each resulting rectangle the table endpoints cut a finite grid.
  Containment of each closed cell in a single row suffices, including seams.
* `check.py` pins and parses `V207.py` and `V209.py`. It evaluates their
  original check formulas and admissible parameter rules. Decimal tokens
  and tree strings are read as exact fractions. Every division is rational.
  For each radical the script verifies by squaring that the returned
  multiple of 10⁻¹² is strictly above the square root and its predecessor
  is at most the square root.
* A proposed tree supplies only a split direction or a parameter tuple.
  Every root comes from the source tables. Both closed children are
  constructed at the exact midpoint, so their union equals the parent.
  Either split direction is sound regardless of the search heuristic.
  Every leaf must use a source-permitted choice. A negative D upper bound
  discards the box. Otherwise the returned A and ordinary or linked Schur
  remainder H must both exceed 1/100000. There is no fallback.
* Only after completing a dimension does the checker compare output to
  the old logs. The comparisons include the exact minima for each root and
  the tree hashes. Path digits 0 and 1 in the new log mean left and right
  from a zero-based root. The printed intervals use integer division
  after all exact comparisons.

The saved V207 certificate has 54,945 leaves. The earlier note mentions
54,949 for another search. This check concerns the saved partitions and
does not reproduce a particular search order. It independently checks
their arithmetic and coverage while sharing the primary formulas.
The reduction to these inequalities, the pressure and spectral hypotheses
and the complementary sectors require separate arguments.

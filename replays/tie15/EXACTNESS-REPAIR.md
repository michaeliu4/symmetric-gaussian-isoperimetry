# Exactness repair discovered in this audit

The pinned V219.py, V222a.py, V222b.py, V225a.py and V225b.py all contain
`z0=max(0,p/ru**2-1/p,1/t-t/rl**2)/2`.
If the two rational candidates are nonpositive, `max` selects the integer zero,
and Python `/2` produces binary floating-point `0.0`. In particular the next
expression `q(.85)*F*z0*z0 + ...` becomes floating point in a Fraction run.
Thus the claim that every original accepting calculation uses exact rationals
is not established by these programs as written.

The defect was exposed by substituting installed `flint.fmpq`, which refuses
mixed operations with float, for Fraction in otherwise unchanged owned replay
copies. V219 failed after its first 11 rows; V222b failed later at the same line.
These are exactness/type failures, not negative scalar signs.

The repair in all five owned copies is `max(q(0),...)/2`. Original source bytes
are retained in `originals/`. This does not alter any mathematical interval,
selector, threshold, square-root ceiling, or inequality. The installed fmpq
backend performs exact rational arithmetic; decimal input is first parsed by
Python Fraction. Floating screens in the original routines still only propose
witnesses. Strict fmpq acceptance exposes any remaining float leakage by error.

Original replay outputs and all failure outputs are preserved. All five full
repaired runs now pass; `completed-comparison.json` verifies every row's region,
leaf count and depth against the frozen outputs. Four repaired logs change
last-place printed decimals (maximum difference 8.11e-16); V225b is byte-identical.
The complete V225a prefix+suffix is `V225a.complete.out`,667 rows/274002 leaves.
No incomplete row is counted. A partial run or old success line was never
used as the completed repaired certificate.

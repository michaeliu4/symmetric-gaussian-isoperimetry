# k15 audit replay packet

Read ../../reports/tie15.md for scope and remaining dependencies.

Frozen source commit: base-edition.
Fetched original files are hash-verified via fetched-provenance.json.
`originals/` preserves unmodified exceptional scripts and archived logs.

The five V219/V222a/V222b/V225a/V225b owned working copies use exact fmpq
rationals and repair `max(0,...)/2` to `max(q(0),...)/2`; see EXACTNESS-REPAIR.md.
`portable/` and `portable-repair.diff` provide the reviewable one-line repairs
on the original standard-library Fraction programs, without flint or C. They
are semantically the same repaired arithmetic; the completed full audit runs
use the stricter fmpq backend to reject any residual float leakage.
Four S98 central/tail copies change only the exact rational constructor.
`exact-python/` holds repaired exceptional scripts before proposal acceleration.
The working exceptional scripts use a C-compiled **proposal-only** float screen;
the full exact Python/fmpq check still decides every acceptance. The compiler
is `build_screen.py`; its generated C and ctypes wrapper are retained. 320
source/C proposal comparisons passed, but screener accuracy is not a proof
premise. An inaccurate screen can only cause more subdivision or failure to
finish; it cannot accept a sign. No mathematical constant, region or threshold
changed. V219 also has this proposal filter before its unchanged exact check.

Independent reconstructions:

- independent_high.py / independent_high.out: radial and upper-price controls.
- independent_cubic.py / independent_cubic.py.repaired.out: all 36 lower cubic controls.
- interface_constants.py / interface_constants.out: variance, aperture, tails, skew budget.
- coverage.py / coverage.py.repaired.out: all physical sector joins.

Source certificates and their relevant changes were inspected. R215.js and the two
*-independent-endpoints.js files use BigInt rationals. Python requires the
installed python-flint for the strict rational backend; independent_high.py
also requires SymPy. No numerical floating-point screen can accept a box.

Run one certificate at a time from this directory, preserving existing logs.
`serial-status.jsonl` records the initial run, including the detected type
failures and the obsolete pre-repair V222a run stopped locally. Those failures
are preserved; they are not negative sign results. `repaired-status.jsonl`
records the final repaired exceptions as they complete. V225a's first 162
complete repaired rows are V225a.py.replay.out; its remaining 505 rows are
V225a.py.repaired.out. V225a-resume.json records the exact split; the incomplete
row was rerun from its beginning. Combine these two outputs in that order for
the full 667-row certificate. Replaying the unaccelerated `exact-python/`
sources requires this directory on PYTHONPATH for exact_rational.py.

The scripts check finite reduced scalar inequalities. The geometric
reductions, spectral comparisons and global contact foundation require the
separate dependencies named in the report.

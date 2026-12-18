# Exact repair to R282, small-curvature branch

Pinned source: R282.md at base-edition, SHA-256 c3829cc434fe1a5befc947abc3ef3b4585bae2f72c1ebc33f3e77c641a93beda.

In §1 replace the coefficient `-xi T/.6` inside the displayed Y definition by `-xi u0^2 T/.6`. The latter comes from multiplying the bracket by `u0^2 T^2 D2`. Use the corrected Y also in P.

With unchanged d=21, u0=1.375, delta=.00038 and xi=.000125, the minimum transformed coefficients are:

| interval | Y corrected | P corrected |
|---|---:|---:|
|[8,20]|2.402256478980927…|1.264671088389867…|
|[20,47]|5.934987540573068…|13.51159965069488…|

The displayed source minima should therefore be replaced by conservative lower bounds 2.40 and 5.93 for Y, and 1.26 and 13.51 for P. All signs remain strict. The subsequent spectral closure and its conclusions are unchanged.

Exact replay: `spectral_exact.py`. This repair note does not modify the frozen original.

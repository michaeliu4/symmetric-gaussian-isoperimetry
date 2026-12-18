# k=15, effective n=16–48 audit

Status: **COMPLETE within the assigned k=15 finite-contact scope.** All repaired exceptional-sector replays, all central/tail/shifted replays, all 36 independently reconstructed high-band cubic controls, the mixed upper-price and residual controls, and the exact physical-region union checks passed. The local k=15 coverage is effective n=16–48, conditional on the shared geometric/contact prerequisites listed below. Three source/certificate corrections are required and are explicitly recorded. No unresolved local sign or region-consumption gap remains after those corrections; this is not an unconditional global-theorem verdict.

Source: frozen `base-edition`. Owned evidence: `../replays/tie15/`; fetched-file blob provenance is in `fetched-provenance.json`. Shared `src/` was read-only.

## Coverage and hypotheses

All conclusions concern a strict positive maximizing T133 contact at the **15/16 cylinder knot**, on a smooth compact convex essential core with the ordinary and spare-line stability required by the cited reductions. They are not off-contact inequalities. Effective dimension is n=d+1, where d is the actual tangent dimension.

| Effective n | Tangent d | Actual local chain |
|---|---|---|
| 16–20 | 15–19 | B206: V217–219, S98zzzp/q |
| 21–25 | 20–24 | B207: R296–297, corrected V220, V221, S98zzzr/s, V222a/b |
| 26–29 | 25–28 | B208: R298–299, V223–224, S98zzzu/v/w, V225a/b |
| 30–33 | 29–32 | B213: R215 angular variance bound, S99b lower cubic, **third** V228 row |
| 34 | 33 | B212: S99a lower cubic and adverse-ratio branch, V227 .830 row |
| 35 | 34 | B211: S98zzzz lower cubic, V226b .840 row |
| 36–48 | 35–47 | B210: S98zzzy lower cubic, V226a |
| 40–48 (redundant) | 39–47 | B209: S98zzzx lower cubic and **last amended** V226 row |

For B213 the common actual bounds are a in (.1897,.2005), mu<.270, L/T<.857, T/D<.692. These fit V228 row 3's a in [.1897,.201], mu<=.283, L/T<=.857, T/D<=.693. The lower .225D and upper .224D prices contradict since D>0. For B212: a in (.18755,.18981), mu<.278, L/T<.830 fit V227; .250D lower versus .248D upper. For B211: a in (.1854,.1866), mu<.267, L/T<.84 fit V226b; .271D lower versus .260D upper. B210 has .298D lower versus .295D upper. B209 is subsumed; it must use the V226 last-row .384 price with mu<=.26, d>=38, L/T<=1.22, not silently substitute a different row.

## Substantive certificate correction

The pinned V219.py, V222a.py, V222b.py, V225a.py, V225b.py all calculate `z0=max(0,...)/2`. When zero wins, Python evaluates `0/2` as float `0.0`. This contaminates the expression for E and its discriminant with floating point under ordinary Fraction arithmetic. Therefore their stated fully exact acceptance property is false as written. A strict exact `flint.fmpq` substitution exposed TypeError failures in V219 and V222b at that line. These were type/exactness failures, not failed mathematical signs.

The owned repair changes the zero to `q(0)`, leaving every mathematical formula, threshold, region, and selector unchanged. Original files and failure outputs are preserved. `EXACTNESS-REPAIR.md` explains this. All exact-rational backends parse decimal input via Python Fraction; floating screens remain proposal-only. To reduce shared-CPU runtime the floating proposal function was later compiled to C from the Python AST; **every acceptance still invokes the repaired exact Python/fmpq check**. The unaccelerated repaired copies are in `exact-python/`. Portable original-Fraction one-line repairs, with no flint or native library requirement, are in `portable/` and `portable-repair.diff`. V225a's first 162 completed repaired rows are preserved as a prefix, with explicit resumption at row 163; no incomplete row is counted.

All **five repaired exceptional certificates completed with exit 0**, including every resumed V225a suffix row:

| Certificate | Rows | Accepted leaves (including empty boxes) | Maximum depth | Minimum displayed A | Minimum displayed final sign |
|---|---:|---:|---:|---:|---:|
| V219 | 132 | 41,181 | 17 | .000200000120203 | .0000119563321056 |
| V222a | 754 | 114,137 | 14 | .0115370099673 | .0000103715410023 |
| V222b | 280 | 39,895 | 28 | .000825492293856 | .0000100024577278 |
| V225a | 667 | 274,002 | 22 | .00201363823381 | .0000100046082466 |
| V225b | 33 | 3,109 | 17 | .784580628378 | .000311605567576 |

The strict acceptance threshold in the programs is the exact rational 1/100000 for **both** quantities. Display decimals are summaries, not the accepting arithmetic. `compare_completed.py`, `completed-comparison.out` and `completed-comparison.json` verify every original row's support/pressure identifiers, leaf count and maximum depth. All partitions agree exactly. V225b is byte-identical. The other four differ only in last-place printed numbers after removing the original float leakage, with maximum differences <=8.11e-16. Thus it would be incorrect to claim all five repaired logs are byte-identical; their exact acceptance and complete partition coverage are established.

V225a resumption was explicitly checked: `V225a-resume.json` pins the 162-row exact prefix in `V225a.py.replay.out`; `V225a.py.repaired.out` contains all 505 suffix rows. Concatenation creates `V225a.complete.out`, 667 rows, compared row-for-row to the frozen original. Row 163 was rerun from the beginning after the interrupted local search and passed 27,001 leaves/depth22 with the tightest sign .000010004608246570374. There is no missing, duplicated or partially counted row. The complete lower-n26–29 sign is therefore supplied, including the three extra local witnesses for the historical difficult positive rectangle.

A second correction, identified by the independent bootstrap auditor, concerns V223 §1's assertion that P is positive on the entire displayed (r,e) rectangle. That is false near r=1.03,e=0. The needed replacement is: P>=0 on actual physical states by the angular estimate, and P increases as e moves from an actual value to 1.115. The upper-envelope argument needs only that physical-start path, not positivity on every abstract rectangle point. See the separate `15-bootstrap.md` report for its full reconstruction. This is a prose/domain repair, not a negative physical-state certificate.

## Independent arithmetic already obtained

`independent_high.py/out` reconstructs the formulas from the proof text with SymPy exact rationals and rational square-root brackets, rather than reusing the source certificate functions. It checks all six relevant Gaussian-moment upper sums, the degree-10 radial remainders for V226, V226's final row, V226a, V226b, degree-18 remainders for V227 and V228, all mixed quartic controls for six V226 rows plus V226a, two V226b rows, three V227 rows, and all three completed V228 quadratics.

- V227 curvature upper sum 0.10015911747500436 < .10016 (tight margin 8.8252e-7).
- V228 curvature and q-slope upper sums 0.09996612668998633 < .100 and 0.1699234108328414 < .170.
- V226a radial minimum .0021948008975; final-price quartic minima .0002903375169 and .0014000016189.
- V227 .830 final-price minima .0001158026792 and .0002068150264.
- V228 third-row completed price .22367296791401162 < .224; first/second rows .2162271205215385 and .22059518598043965, respectively.
- Original exact S99b and S98zzzy endpoint JS replays passed all six controls apiece.
- R215.js replay passed the three angular principal-minor controls, with degrees (12,12), (18,22), (24,24), minima 1.33, 5.3067, .182395867146004.
- `interface_constants.py/out` independently verifies R215's completed coefficients .561556383533 and .218229792149, yielding T/D<.691848133180<.692; all six V226a lower a endpoints including d=34; the p>=1 unbounded-tail losses (4.598634<4.835, 5.357001<6.307, 6.182422<8.015); and V225b's globally fixed skew-column domination, with rational margin >.05522.
- The same independent script checks V218's two global quartic inverse floors (.424760447197, .410960890096 >1/2.46) and V224's three final inverse-metric quadratics (minima .001413020968, .001377250299, .006041560880) and both centered-norm quadratics (maxima 3.072992324, 3.079142942 <1.76²).

`independent_cubic.py` now passes all **36** lower cubic controls: 12 for the redundant B209/S98zzzx route, six each for S98zzzy, S98zzzz, S99a and S99b. It brackets every root by exact rational bounds at 30 decimal places, tests positive denominators and the full mixed controls, and verifies the final reference-price margins. The tightest S99a control is .0000944139315; the tightest S99b control is .0001243246740. These are independent reconstructions, not reread success lines.

`coverage.py` independently passed the complete physical rectangle union including every closed join, with 156, 1056 and 996 physical grid cells for n16–20, n21–25 and n26–29. It uses the nonuniform support endpoints of the actual exceptional scripts, the central rectangles and the shifted negative sectors, and the exact physical bound p²<=1.20+L, 1.284+L or 1.326+L. The unbounded tails begin at L=1.20,1.20,1.30 respectively and overlap the finite closure at those boundaries. Every region now has its completed sign replay. All computation was run serially, one CPU process at a time; no audit process remains running.

The four central/shifted/tail replays have also completed, with outputs **byte-identical** to the frozen original .out files (not merely matching a success message):

| Script | Accepted central rectangles | Minimum four recorded quantities |
|---|---:|---|
| S98zzzq.py | 223 | .0014026000, .0005523918, .0005523918, .0005523918 |
| S98zzzs.py | 1,585 | .0000814168, .0000180363, .0000180363, .0000180363 |
| S98zzzu.py | 2,837 | .0001245080, .0001126660, .0001126660, .0001126660 |
| S98zzzw.py | 6,155 | .0000882585, .0000065504, .0000065504, .0000065504 |

The first three include their full stated tail Bernstein checks. Fetched originals were verified against their Git blob SHA, including source and archived outputs; provenance is recorded in fetched-provenance.json. The central copies differ only in the exact rational constructor. Exceptional acceptance differs only by this constructor and q(0); the proposal-only acceleration and V225a prefix/resumption are documented separately.

## Analytic interfaces inspected

The high-band physical cubic uses the physical tangent operator and the same complementary trace in its lower and upper estimates. The monotonic endpoint reduction is consistent: lowering D first increases the right-hand side and decreases the left; at fixed D lowering d,b increases y and the right factors. The condition on the positive squared bracket is explicitly required. This does not permit a change of law or a second inverse cost.

V224's key noncommuting identity was checked algebraically: from C=N-FΣ⁻¹F and Σ=I-N+bF, conjugation gives Σ⁻¹=I-ab T+a²T²+J with T=Σ⁻¹/²(F/a)Σ⁻¹/² and J=Σ⁻¹/²CΣ⁻¹/². The step from the polynomial-in-T inequality to T-uI>=1.74J uses only commuting functions of T on the upper side, not commutation with J. Its final inverse and centered-norm scalar bounds were independently reconstructed as recorded above. This still takes the stated R298–299/V223 covariance and pressure inputs as premises.

For low bands, selectors j,U,V and tangent duals are pointwise algebraic completions, not choices of differentiated test fields. The global taper, multiplier and centering charge stay fixed within each band. The fixed zero-cost skew correction in n26–29 is radial only. S98zzzv's conditional divergence proof does not divide by the radial gradient and handles atoms. V225b requires U>=.71 wherever L<-.12 and uses both projected column bounds; the script's selector paths meet that restriction. Its shift is zero on L>=-.12. V225a's mixed projected-column bound is used only when the sign is fixed nonnegative, and uses the larger opposite-sign envelope otherwise. V212 Schur and V197 polar restorations are alternatives, not additive credits; tangent-compensated labels disable the latter. The true pointwise radial L and the dilation L in V226–228 are different variables and are not identified here.

## Dependencies not independently closed by this assignment

The separate supporting audit `15-bootstrap.md` has now completed the T215–218 scalar controls, V218/V221/V224 bootstraps, centering bounds and V220/V223 transport checks, using shared spectral T212/T213 and the applicable R195 actual-tilt estimate. Its recorded transport minima include V220 .0321114154554, V223 .0189178815299/.120594847527, and final V223 cubic .00045884020925. Besides the V223 physical-state restriction above, it gives a consumer repair for T217/T218: replace the unlisted .66/.69 angular products by the common .71 bound and Cii<.81/.73 without changing the final C2/Ct controls. These are results of that independent supporting audit, not duplicate checks claimed here. See that report for their exact scope and source chain.

This audit does not re-prove the T133 contact construction, regularity/compactness/convexity, permission for spare-line stability, rank-knot ordering, dimension-48 cap, or pressure brackets. It relies on the supplied source statements for those shared inputs.

The long prerequisites R296–299/R302–303 and the shared R193/R193a first-coordinate inverse tangent, R245 noncommuting comparison, R271 two-node angular transfer, R27 covariance identities and raw exterior/Cayley foundations are not independently closed by **this** report; consume their designated shared audits. The T212–213 and centering/V217–224 portions now have the supporting audit above, so they are no longer unfinished local computations. T212 dominates T211 over d>=15, because their floor difference is .00145d−.018>0; it therefore supplies all three conservative low-band lambda inputs without importing T211's separate width premise. R215's scalar angular matrix controls are reproduced here; its geometric two-node reduction remains a shared premise. Use the current corrected V220 (equivalently V220-REVISED) with the identity a²(n−r*)=D+(c−a)(1+a/c−ab)/c, without the invalid historical extra a/c factor. The original universal moving-frame source is the long filename `S98zzzb-WORKING-CENTERED-FRAME-SCALAR-REDUCTION.md`, not the nonexistent `S98zzzb.md`. Version map and S-AUDIT-01 were read; current Rank R215 is not the unrelated earlier pressure-series script of that integer.

Final consumption verdict: conditional on those explicitly scoped shared foundations and the two supporting bootstrap wording repairs, B206/B207/B208 now have complete exact local coverage, B210/B211/B212/B213 have independently reconstructed compatible lower and upper prices, and B209 is a checked redundant subband. Thus every eligible effective n=16–48 at k=15 is covered. No gap remains in the finite certificates, their repaired acceptance, dimensional parameter intersections, nonuniform joins, common-field consumption or V225a resumption. There is no independent off-tie conclusion, prescribed-ambient claim, equality classification or global acceptance here.

No full theorem acceptance, formal verification, external referee acceptance, or historical priority follows from this report.

# Midlow audit: 11/12 and 12/13, effective dimensions through 24

Audit date: 2026-12-17. Source reference: `base-edition`. Scope is the actual positive maximizing T133 contacts, conditional on their smooth compact convex essential-core reduction and admissible spare-line odd tests. This is not a statement about arbitrary fixed-dimensional minimizers or every stationary core.

## Verdict and exact coverage

**Conditional PASS for the assigned blocks, using the corrected exact replays.** No integer or support-region coverage gap or failed mathematical sign was found. All assigned operative replays and the independent checks below have completed. One substantive certificate implementation defect (a zero branch producing a float) was repaired in V245/V245a; a separate exact decimal-parsing adapter was required for R232/R233. The general variational, spectral, angular-shape and displacement prerequisites are not all independently reproved in this report; thus this is not an unconditional end-to-end verification of the whole theorem.

| Tie index k | Effective n | Tangent d=n-1 | Package |
|---|---|---|---|
| 11 | 12,13,14 | 11,12,13 | B242: T236, V244, S99v, V245 |
| 12 | 13,14,15 | 12,13,14 | B242: same |
| 11 | 15 | 14=k+3 | B245: T238/V245a at D*<=.125; R233 at D*>=.125 |
| 12 | 16 | 15=k+3 | B245: same |
| 11 | 16 through 24 | 15 through 23 | B244: R231, G284, G285, R232 |
| 12 | 17 through 24 | 16 through 23 | B244: same |

All dimensions here are essential/effective. None is prescribed ambient dimension. R233's high-excess branch uses R232 III, whose proof only needs d<=23, not d>=k+4. This is essential to its application to d=k+3. At D*=.125 the two branches overlap. R233 also covers the .146 and .24 seams.

## Moving-frame audit

The field is genuinely common: `alpha=.85, beta=.16, sigma=.90, rho=.17`, `eta=min((2/3)^3 L_+^4,L_+)`, `L=a²(|Y|²-E|Y|²)`, `B=b/a`, `p=au`, `D=1+D*+L-p²`. In contrast R231–R233/G284–G285 use `B=ab`, `L=Lambda/b²`, and `D=D*`. These symbols cannot be carried between the two proofs unchanged.

The original identity was read in S98zo-CUBIC-ODD-GRADIENT-CANCELLATION.md, the field reduction in S98zzzb-WORKING-CENTERED-FRAME-SCALAR-REDUCTION.md and S98zr.md, and centering in S98zzzp.md. These were fetched at the pinned reference into `replays/midlow/originals/` because several short hyperlinks are shorthand rather than actual filenames.

The reciprocal regression `K=a^-1 E[(nu/p)Y^T] Sigma^-1` is fixed for the whole boundary; H0 is odd and orthogonal to position. A constant spectral split is applied before the local Young parameter j is chosen. The local j,U,V and V244 t,s are algebraic completions, never differentiated. The two columns share the same K and their cross term uses K^-1 K=I exactly. V197's polar alternative and V244's constrained-column alternative are selected separately; the scripts do not add their savings.

V244's use of both projections of (K-kappa I)X is consistent with the Frobenius gradient split. The normal column costs `R|Q+W+gX|²`, while the remaining tangential part costs at least `R|Y-p(W+gX)|²/D`. Their infima use denominators `R+Dv+s` and `R+s` respectively. In particular the code correctly keeps the latter for the perpendicular component. At D=0, X=W=0; this avoids dividing by a physical zero in the derivation. An independent symbolic elimination is saved as `v244_symbolic.py`.

The three central rectangles are `[-.28,0] x [.92,1.348]`, `[0,.25] x [.92,1.348]`, `[.25,.45] x [1.015,1.15]`. V245's eight rectangles cover their physical complement through L=1.50. The inequalities `p²<=1.195+L`, `p>.35` imply `L>-1.08`, `p<.96` if L<=-.28, and `p<1.65` through L=1.50. Thus there is no missing small-p or negative-L edge. The unbounded tail starts at L=1.50, exactly where the quartic taper meets L. The conservative left derivative is used there; the first-order Lipschitz integration by parts has no derivative atom. The tail includes p=1 from both sides and its s=1/L=0 compactification is a valid closed sign bound.

V245a deliberately replaces the rank-dependent D* cap of V245; it does not reuse T236 outside d<=k+2. The actual G285 floors .08428 and .08682 lie inside its [.084,.140] interval, and the T238 branch ends at .125. Use the corrected k2 floor 1.959, not 1.96, for this fourth effective rank. The centering formula in S98zzzp (P.4) depends on D*<=.24 and 1<=B<=1.19, not its earlier knot-specific b aperture; the new moment bounds are supplied explicitly. The debit is below .016 EL² against the .018 EL² allowance. If EL²=0, the compact convex full essential core has constant radius and is a centered sphere; no positive strict contact survives that case.

## Middle-band audit

R231's two-copy inequality genuinely uses the symmetric-matrix Hilbert norm `tr(MH²)` and subtracts the projection onto `tr(MH)`. Its Jensen W estimate prices a different quantity in the coupled clock inequality. I found no duplicated trace allowance in that step. Its proof is scalar after the stated T213/shape inputs; independent exact rational endpoint checks have been prepared in `independent_checks.py`.

R232 retains the same normal covariance in both exterior and interior tests. For short excess its exterior constraint gives an affine lower support for L. After multiplying the residual D2(D)=A0-A1/D by D, the interpolation is affine, so the two endpoint checks imply the required sign. This would fail if L were independently set to zero; the operative script keeps the credit. For rows II/III D2 is increasing because g<y<w/b. In R233 the rank identity D*=(k+3)a²+ab-1 is retained in all three coefficients V1,L2,D2; inspection confirms the script does not replace any of these by incompatible excess endpoints. The change from V239's -V1 test to -(V1+B H1) is justified by T234 section 2 and T231's identity h-Bv=a³ E[X^T A X]>=0, using convexity. This relation must remain explicit when assembling the manuscript.

Odd spectral inputs are dimension-correct: T222e can give sigma=.694 for d<=14, .676 for d<=17; T222h gives .69325 for k=12,d=15; T222g gives .636 for d<=23, and .630 when padded to 24 in R231. Their physical mode index is d+2=n+1. Padding curvature slots does not pad the drift dimension or mode count. The general validity and operative replays of those lemmas belong to the shared-foundations audit.

## Evidence and remaining checks

Original replay copies, corrected exact copies, logs and exit/time ledger: `replays/midlow/`. Source copies were made before execution; the original source directory is unchanged. `runs.jsonl` records actual exits. Scripts ran sequentially with one CPU. In the **corrected** V245/V245a replays, float trials only propose witnesses, followed by asserted exact rational acceptance. R232/R233 check numerator and denominator Bernstein controls separately. Their printed values divided by the origin denominator are sign certificates, not uniform numerical lower bounds on the rational functions.

| Replay | Observed result |
|---|---|
| S99v.py | PASS: 545 central rectangles; minima A=.007812354068176408 and the three other reported entries .00011557523887757288. All 25 exact tail checks pass, minimum 6.691199942964257e-9. |
| T238.py | PASS: 156 central rectangles; minima .03395938478706121 and .00022426798943351185. |
| G285.py | Completed exit 0. Printed moment and polynomial values all meet the stated thresholds; see comparison below. |
| V245a-exact.py | PASS: 24 rows, 9,614 leaves including vacuous cases, depth 19; minima .0005443142022194818 and .000010684009769760465. Original V245a.py completed with the same values, but its zero-branch float contamination makes that original run insufficient. |
| V245-exact.py | PASS: 80 rows, 62,477 leaves including vacuous cases, depth 22; minima .000017786954720681122 and .000010382891554026265. Original V245.py deliberately stopped after the same defect was identified; partial log retained. |
| R232-portable.py | PASS: 62 numerator/denominator sign checks, maximum bidegree (16,18), minimum normalized numerator .0003805199687643202; all six center, covariance and quartic checks pass. |
| R233-portable.py | PASS: 40 numerator/denominator sign checks, maximum bidegree (16,18), minimum normalized numerator .0011587327158834957; all four support, center, covariance and quartic checks pass. |
| R232.py, R233.py | Original copies stopped before any sign check: installed python-flint rejects QQ(decimal_string). Original failure logs retained; the portable copies change only exact parsing. |
| independent_checks.py | PASS: independent exact rational R231/T236/T238, centering and exterior-support endpoint checks. |
| v244_symbolic.py | PASS: exact symbolic elimination recovers both parallel and perpendicular coefficients. |

**Certificate repair.** The parent identified `z0=max(0,...)/2` in V245/V245a. On its zero branch Python produces 0.0, and E and the Schur acceptance can become floating point. The original successful output is therefore insufficient. `V245-exact.py` and `V245a-exact.py` replace the zero/divisor by `q(0),q(2)`, use flint.fmpq with exact Fraction parsing of decimal strings, and assert rational/integer types for every accepted A,J. No proof coefficient or domain is changed. This repair and the separate R232/R233 decimal-parser adapter are recorded in `replays/midlow/PROVENANCE.md`.

The repaired V245/V245a leaf counts and printed minima agree with the claimed values. R232's short-excess endpoint pairs are (.002229538413122196,.002229224410663604) and (.00043567163800394253,.000435638256951297). R233's four D2 signs are .0050755984253343074, .010662615485411904, .0011587327158834957 and .005859278979812896. These close the exact finite cases listed in the coverage table, conditional on their analytic inputs.

The independent checks prove R231's final T contradictions with rational lower/upper gaps exceeding .04873192 (k=12) and .01521248 (k=11); all four T236 feedback contradiction margins; T238's two position-orthogonal gaps exceeding 1.6909314 and 1.6911962; and centering debit bounds .0155584434 and .0157655197. Directed square-root enclosures use integer square roots with 15 decimal places. R232's excess-floor gaps exceed 7.31295e-6 and 1.63435e-5; the affine-support derivatives remain strictly steeper than the proposed lines. G285's fourth-rank lower-excess floors have positive gaps exceeding 2.33474e-6 and 2.91721e-6.

G285 gives `(F+,G,degree-15 lower, dG,dF)` respectively `(0.09483862157828525,0.16730108552196768,0.062181195300513706,0.16236627068307488,0.11256469375692754)` and `(0.09319147031630184,0.16572035627782006,0.05935086681908539,0.16016757775332502,0.11087404004545234)`. Its density ratios are `(1,2.3690729487273527e-5,2.0578683518188537e-10)` and `(1,3.5776993843089874e-5,1.374098352340662e-10)`, with positive constant terms in every case. Radial minima are `(.13856028813350935,.05523613603113643,.523014856881288)` and `(.12456338093218,.03949244168541521,.5008606588740308)`. The cleared density denominators are positive for positive r by their definitions; the code separately verifies the zero constant before dividing out r.

G285.py does not assert every printed quantity. Its printed moment floors, density controls and radial controls must be compared with the stated thresholds. G285-replay.md returns 404 at the pinned reference; this is a stale companion reference, not evidence of a failed estimate. R231.py and G284.py also do not exist at that reference and are not required companion scripts promised by those two notes.

Inputs still conditional here include the T133 contact construction and strict reference-pressure relation, ordinary and spare-line stability, R27 and R216, R305–R309 angular/shape/clock comparisons, T212/T222 spectral floors, and the general V229/V227/G265/G283 displacement mechanism. T236's and T238's numerical aperture feedback has been read and selected decisive endpoint contradictions are independently checked; this report does not claim every inherited matrix-moment inequality has been reconstructed from first principles.

No mutation to source proofs, accepted claims or manuscripts was made.

For assembly, use the corrected exact scripts and retain both original failure histories. Preserve the hypothesis restriction to a genuine dimension-free winning contact, the tangent/effective-dimension conversion, the two different meanings of B,L,D, the shared centering allowance, and the h>=Bv relation. Do not describe this report as a fresh proof of the inherited global reduction or all its external inputs.

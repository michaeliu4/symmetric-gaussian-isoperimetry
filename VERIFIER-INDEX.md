# Computations for the Gaussian profile, 18 December 2026

Use the [contact table](contact-ledger.csv). The equations in the paper specify the reductions. The table selects the local notes and implementations used for each pair. Short names in the text denote mathematical calculations, not a chain of version numbers. Paths below are relative to this archive. Begin with `python3 -B verify.py` in a clean extraction. For the full checks, use [CHECKS.md](CHECKS.md), [REPLAY.md](REPLAY.md), and the local instructions. The short suite alone cannot certify the theorem.

## 1. The three-dimensional illustration

The [rational check](illustration.py) bounds the masses and perimeters by Taylor polynomials of degrees 35 and 36 for the exponential. It also checks the order at the two rounding endpoints of each crossing and the displayed half-mass value. This illustration has no role in the proof of the general theorem.

The first-rank table in Appendix A is reproduced in [radius-table.tex](revision/radius-table.tex). The [table checker](revision/check-table.py) uses this exact excerpt as its input.

## 9. Outer phases

Use [the list of calculations](release/checks/outer/README.md) for the radius, pressure, support, spectral and interface tests. The six files there run from their own directory. For the underlying intervals read the files in `reports` named `outer1.md`, `outer34.md`, `outer56.md`, `outer7.md`, `outer.md` and `chi8.md`. The roles of identifiers which might otherwise be ambiguous are as follows.

| In the paper | File in src |
|---|---|
| S71, stability | S076-ALL-RANKS-AT-LEAST-EIGHT-DISK-CONTACTS.md |
| R094, radius | R093-CHI4-AXIAL-CURVATURE-SUPPORTS-RANKS-5-22.md |
| S094, third phase | S094-ENTIRE-BALL-CYLINDER-ARC-AND-RANK-FOUR-ONSET.md |
| S094, seventh phase | S094-CHI7-RANKS-ELEVEN-TO-THIRTEEN.md |
| S097, fourth phase | S097-CHI4-RANKS-SEVEN-TO-NINE-CONTACT-EXCLUSION.md |
| S097, eighth phase | S097-CHI8-RANKS-ELEVEN-TO-FOURTEEN.md |
| R123 and R130, exterior curvature | RANK-R121-123-CHI8-PROSPECTIVE-APERTURE.md and RANK-R130-EXTERIOR-MEAN-CURVATURE-AND-SUPPORT-CAPS.md |

## 10. Small pressure

Use the four files `src/CONTACT-PRESSURE-018-ASSEMBLY.md`, `020`, `022`, `025`, with the formulas and domain corrections in §10. The 018 route covers all positive pressures through .18. The earlier calculation up to .15 supplies some identities only. Its own terminal inequalities are unnecessary. The final 48 scalar signs come from these commands with SymPy installed.

```sh
(cd replays/medium && python3 -B certify_terminals.py)
(cd replays/quarter && python3 -B independent_exact.py)
```

The first command checks 36 signs, including the G305 variance allowance, and the second checks 12 signs and three gradient comparisons. Supporting files under `replays/` are grouped below.

* `low/` contains `independent_checks.py` for T253, `T256a.md` and `exterior_exact.py`.
* `medium/` contains `analytic-derivations.md`, `analytic-exterior.py`, `certify_face_reductions.py`, `certify_gaps.py`, `certify_weak_axes.py`, `certify_gradients.py`, `certify_local_polars.py`, `certify_polar_prices.py`, `certify_r256_257.py`, `certify_r263_266.py` and `certify_s20_tangent.py`. Use the T260, T263, T266 and V271–V279 files specified in §10.9.
* `quarter/` supplies `low_lambda_exact.py`, `spectral_exact.py`, `v283_exact.py` and `repair_exact.py`. Use `s29_interval.py`, `damping_interval.py`, `quarter_scalar_exact.py` and `pressure_moment_interval.py` with the accompanying interval kernel in `quarter-extra/`.

## 11–13. Dimension and the individual comparisons

Section 6 supplies the matrix inequality. The additional trace term in the second projection is accounted for in §11.7. Use that identity in place of the sentence after V238 (238.1) before scalar elimination. [The cap routines](release/checks/cap/) cover 49 through 62. Use `python3 -B release/checks/cap/trace_verify.py src` to check the 40 parameter rows for the 36 affected pairs. Do not drop the compensating trace square.

For the ten-dimensional pair read [the shifted-mean calculation](reports/direct-ten.md) and [the fixed pointwise calculation](replays/ten/R143-CONVEX-RANK-TEN-COMPARE-AT-THE-NINE-TEN-KNOT.md). Both use the comparison sphere at the crossing. The following commands include the exact pointwise replay. The latter requires python-flint 0.9.0. The short suite covers the first two checks.

```sh
python3 -B direct-ten.py
python3 -B release/checks/low/tie.py
node replays/ten/R143-exact-knot-interval-check.js
node replays/ten/B067-angle-endpoint-directed-check.js
node replays/ten/B067-support-and-Mills-directed-check.js
python3 -B release/checks/low/knot_ten.py
```

The last check reads the two integer arrays and reconstructs the 19,608 coefficient comparisons, including the 32 structural zeros. The directed radius transfer and the angular projection are proved separately. The comparison of the ordinary ten-dimensional profile with the cylinder envelope is no longer a premise.

The [lower rank source table](release/checks/low/sources.csv) and [upper rank source table](release/checks/high/sources.csv) identify each group of local proofs and principal programs. Follow their respective [lower](release/checks/low/README.md) and [upper](release/checks/high/README.md) instructions. In §12 use the rational-zero and decimal-parsing repairs in the listed implementations. The main counts for the supporting calculations are as follows.

| Lower rank | Accepted coverage |
|---|---|
| 9, 10 | 939 central cells, 25 tail rectangles, 7,105 middle leaves, 6,185 adjoining leaves and 1,193 high-support leaves. The negative and low-support tests cover 38 and 50 base rectangles with 20,809 and 26,088 leaves. |
| 11, 12 | 545 central cells and 62,477 complementary leaves. Fourth-rank checks give 156 central cells and 9,614 complementary leaves. |
| 13 | 274 central cells and 13,358 V243 rectangles including those discarded as empty. |

Use `replays/earlylow/V246.md` and `V246a.md` for the bilinear identities. S80 is in `src/S091-LOEWNER-SCALAR-REDUCTION-FOR-ANGULAR-TENSOR.md`. In §13 start with `src/S98zzzb-WORKING-CENTERED-FRAME-SCALAR-REDUCTION.md`. Under `replays/` use `tie14/S99r.py` and `tie14/V242-exact.py`. Under `tie15/` use the S98zzzq, S98zzzs, S98zzzu and S98zzzw programs with the five corrected scripts under `portable/`. For dimension 17–27 at the last crossing use the `-exact.py` programs in `tie16/` and the separate split-tree checks in [CHECKS.md](CHECKS.md).

## 14. The 16/17 crossing in dimensions 28 through 48

See [the analytic dependencies and the two checks](reports/regression16.md). This is the route for the 21 rows marked `regression16`. The archived large16, selector and affine calculations concern the previous argument.

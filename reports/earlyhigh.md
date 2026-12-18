# Early high-rank contact audit — earlyhigh

**Scope:** k=9, effective n=16–48, and k=10, effective n=17–48.
Here k means the k/(k+1) reference-cylinder tie, d is the actual tangent
dimension, and **n=d+1** is the essential core dimension. The inputs are
actual smooth compact convex essential nonround **positive T133 maximizing
contacts**, with ordinary even stability. This is not an off-contact
inequality or a statement about an arbitrary prescribed ambient minimizer.

**Verdict, 17 December 2026: conditional pass for both assigned bands.**
All 23 original Python replays and the R306.js shape replay passed.
Independent reconstruction gives 1,794 passing rational/interval
comparisons, plus a consumer check of all 19 radial rows. No substantive
failure was found. Two unavailable reference names are repaired below by
direct proofs within exactly the necessary apertures. This verdict remains
conditional on the named shared analytical and global reduction inputs;
it does not promote the full theorem or change accepted claims.

## Coverage and proof locators

All paths below are relative to `src/` unless otherwise stated.
The frozen source reference is `base-edition`.
Fetched originals and replay logs are under `replays/earlyhigh/`.

| Assembly item | k=9 effective n | k=10 effective n | Interior estimate | Opposite exterior estimate |
|---|---:|---:|---|---|
| B223 | 24–48 | 24–48 | R312–313, S99k | R314 |
| B225 | 22–23 | 23 | S99l | R315 |
| B228 | 21 | 22 | R316, amended S99m | R317 |
| B230 | 20 | 21 | R318, S99n | R319 |
| B231 | 19 | 20 | R320, S99o0/S99o | R321 |
| B233 | 18 | 19 | R322, S99p | amended R323 |
| B234 | 17 | 18 | R324, S99q | R325 |
| B236 | 16 | 17 | R326, S99s | R327 |

The unions are exactly 16–48 and 17–48, with no integer gaps. For B223,
S99k treats d=23–34 at gap .565 (T222b), and d=35–47 at gap .500
(T214); it does not import the .565 gap above its dimension range.
B225 and B228/B230 use .580 at d<=27 (T222a).
S99o/p use .660 at d<=19; S99q uses .678 at d=16 and .660 at d=17;
S99s uses .678 at d<=16, all within S99o0's proved scopes.

## What was reconstructed

Read the operative proofs before consulting their reported reviewer
judgments. The scripts `feedback.py`, `angular_exterior.py`,
`moment_clocks.py`, `r313_clocks.py`, `actual_centers.py`, `tails.py`,
`precompression.py`, and `g270_repair.py`
are separate audit implementations. They use exact fractions, enclosing
every square root by integer squaring at absolute width <=10^-30.
Their JSON records retain exact rational bounds, not only success lines.

- `feedback.py`: all **72 feedback rows** of S99k/l/m/n/o/p/q/s. Checks
  incoming caps, normal-operator ceilings, common residual costs,
  numerical-range floors, output shell bounds, and all applicable
  complementary-cubic Bernstein controls and monotonicity margins.
  There are 1,070 recorded comparisons; an already available operator
  ceiling is retained non-strictly where the proof permits that.
- `angular_exterior.py`: 150 comparisons from G267, R306.3, and
  V230.3 with R311's **signed B-minus** rule. This includes every final
  exterior displacement contradiction, S99l's angular improvement,
  and S99m's amended final angular coefficients .281 and .253.
- `moment_clocks.py`: 392 comparisons checking all final clock rows in
  R316/318/320/322/324/326, their variance remainders, coefficient
  roundings, convex endpoint choice and subsequent operator/mean/virtual
  center caps. `r313_clocks.py` adds 64 checks, including the extra cut
  needed to justify the late k9 mean input rather than assuming it.
- `actual_centers.py`: 61 comparisons establish the actual exterior
  centers and both S99s phase-II entries, using the unrounded mean
  lower bound in the center denominator.
- `tails.py`: all 22 gamma-tail parameter applications in R312–326,
  using the 51-term positive exponential lower sum and the actual
  common-defect tail price. The near-tight R324/R326 k9 price is
  .002519604704616239 < .00252.
- `precompression.py`: 20 further exact checks of the R320 preparatory
  trace/clock endpoints and the R322 scalar cubic comparison.
- Original S99n/o/p/q/s scripts reproduce all **126 rational Bernstein
  sign minima**, covering whole closed pressure rectangles. The
  smallest minima in S99o, S99q and S99s are respectively greater than
  4.72588e-6, 5.65097e-6 and 1.09142e-5.
- R216's exact chi endpoint script, S99o0's four spectral rows,
  T214/T222a/T222b, and the R306.js seven shape rows have replayed
  successfully. R306.js gives least principal-minor controls at least
  1.45, 6.3075, and .183286455954620 over its seven rows. Its rational
  transform covers all six rectangles; it is not a curvature sample.

The first `angular_exterior.py` pass accidentally used R327's center
parameters in the R325 row. Correcting this audit transcription against
R325 yields its stated .2692550450 and .2385303771 price ceilings.
The first-pass log is retained as `logs/angular_exterior-first-pass.out`;
this was not a failure of the supplied proof. The first actual-center
check used an unnecessarily rounded-down mean in the denominator; the
retained first-pass log documents that audit weakening. Keeping the
unrounded mean bound verifies every stated center.

## Geometry-to-scalar interfaces

1. **One covariance throughout.** T213 is a shifted Schur complement
   from a post-position odd spectral gap, not a claimed gap for the
   first odd eigenfunction. Its normal and tangential regressions use
   the same normal error. V236.1 projects away linear positions and
   retains the actual nonnegative error E*, with 0<=E*<=R/b² after
   normalization. The S99n/o parity combination therefore gives a
   nonpositive sum in D,L,R/b²−E*,E*. Positivity of both D coefficient
   endpoints handles a possibly negative L coefficient without
   assuming an independent extremizer for L.
2. **No hidden simultaneous diagonalization.** S99m's normal pencil
   argument is a conjugated matrix inequality. S99n's heavy-axis test
   uses Jensen in the spectral measure of F at an eigenvector of the
   normal pencil, and the very same trace Gamma constrains that axis.
   T229's inverse moments include its noncommuting spread correction;
   the common-endpoint condition is essential in S99p/q/s.
3. **The normal recovery is spent once.** T231 replaces the residual
   trace square by its normal-column test. S99q/s retain the V238.1
   gain from the separate middle cross term. Their tilted support
   square replaces the original support square and cancels the signed
   correlation; it is not added as another free recovery. The changed
   H and variance coefficients are tested after the replacement.
4. **Virtual and actual centers stay distinct.** The early angular
   bounds use the exact G267 virtual-center replacement, keeping the
   original f with its true mean. S99s switches to phase II only after
   its first pressure witness and an ordinary-center estimate. Exterior
   R314–327 likewise establish the actual center before reflection.
5. **Compression domains cover the contact.** R312 first derives the
   physical d bound before invoking .580. R316 retains the affine
   pressure/position correction in m. R318 uses B=m/(dy) in the
   relevant term. R320 mixes two simultaneous bounds with a weight in
   [0,3/4]. R322 uses separate concavity in m,L,1/o and tests their
   endpoints; clearing denominators is justified by positive C0.
6. **No tiny-defect hole.** The physical-square bootstraps cover their
   initial full D range; each dual contradiction excludes a closed
   a-rectangle down to its next cap. The final exterior comparison
   handles every D>0 below that cap. L=0 is handled by the standing
   roundness implication in T223; there is no numerical lower cutoff
   on D or L. Pressure endpoints are included in the scalar boxes,
   although actual maximizing pressure is strictly between them.
7. **Physical metric orientation.** R245 means
   `R245-HERMITIAN-SQUARE.md`, not a missing unrelated top-level
   `R245.md`. The shifted physical-square penalty in S99k/l/m is
   .31(V−.10)²/4.4. It follows by square completion against
   0<=D1<=.31I, so the translation has the required direction.
8. **Exterior branching is exhaustive.** R315 splits D at .240 only
   in its k10 radial parameters. R323 uses all four required rows:
   k9 split at b=.336; k10 first handles a<=.248, then b=.3188.
   Its amended lower-pressure reconstruction uses **upper** radius
   endpoints r3, giving b_min upper and c_min lower bounds in the
   correct direction. All final rounded margins remain strictly positive.

The R312/R316/R318/R320 moment-compression scripts also pass. In
particular R320 reproduces minima .0002484103286072628 and
.0014617958204026613 in its two effective-dimension rows.

## Repaired unavailable references

Top-level `G270a.md` and `G270c.md` returned 404 at the frozen reference;
they are also absent from the supplied manifest. Their names should not
remain unexplained references in a publication proof.

`replays/earlyhigh/G270-reference-repair.md` supplies three narrow direct
G267 substitutions sufficient for S99m, R320 §2, and R322 §2. The first
proves the needed .254 L coefficient with J0<.253226728 and square
remainder >.007050198. The latter two give J0<.251282841 and
J0<.256310050, with positive remainders. `g270_repair.py` verifies all
these signs. It deliberately makes no claim to reconstruct an unavailable
G270c statement in other apertures. These repairs preserve the original
attempt count, proof attribution and archived files.

## Limits and shared prerequisites

This audit does not prove the T133 reduction, dimension cutoff n<=48,
existence/regularity/compactness of the winning core, its permissible
orientation, or the full prescribed-dimensional conclusion. It assumes
those global inputs. It checks ordinary stability here; none of these
assigned exclusions requires a spare-line hypothesis.

The core geometric identities and the general two-atom ellipsoid transfer
are shared analytical prerequisites: R27/T134/T215, R193's inverse moment,
S98zzy, R271, G261/G267, T221/T223/T225, V232/233/236/238, T229/T231,
and the global radial-tangent argument V227/V229. Their cited special
parameter values and the noncommuting algebra used in this band have
been checked here. A positive scalar certificate alone would not prove
those identities. The Rank-series R216, rather than its H20 pressure
alias, is the required endpoint source in this band.


## Final replay record

`replays/earlyhigh/logs/summary.json` records exit 0 for:
R216; S99n, S99o, S99p, S99q, S99s, S99o0;
T214, T222a, T222b;
R312, R314, R315, R316, R317, R318, R319, R320, R321, R322,
R323, R325, R327.
The separate `R306-js.out` contains all seven passing shape rows.
The six-polynomial dual minima match their original tables; R322's
sixteen integer control floors also match its table exactly.

`check_radial_logs.py` verifies all 19 radial rows against the consumer's
F, G, ell and d0 bounds and all their coherent-polynomial minima. Thus the
radial scripts' unasserted printed outputs were checked, not merely their
exit status. The smallest F/G/ell/d0 consumer slack is greater than
2.45e-7; every check exceeds 1e-10, far above binary64 print-conversion
error for these bounded rational values. The density-polynomial signs
are asserted in the original scripts themselves.

Use `replays/earlyhigh/run_all.py` for a serial replay; details are in its
`REPLAY.md`. `ORIGINAL-MANIFEST.json` pins all 60 fetched/copied originals
by SHA-256 and Git blob hash. All replay jobs have finished.

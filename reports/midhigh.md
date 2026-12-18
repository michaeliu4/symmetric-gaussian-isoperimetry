# Mid/high contact exclusions: B217, B218, B220

Audit date: 17 December 2026. Assigned reviewer: midhigh. This is a private audit of the fixed snapshot `base-edition`, under `src/`. It is not a proof of the global reduction or an acceptance of the prescribed-dimensional theorem.

## Verdict and exact coverage

**The assigned closure chains pass this audit, conditional on the shared geometric and variational inputs listed below.** I found no substantive gap or false numerical assertion in these chains. I independently reconstructed the physical metric, complementary cubic and shell calculations instead of treating the prior success summaries as evidence. All archived scripts replayed successfully, and their printed bounds were inspected against the proof text.

Effective dimension is `n=d+1`, where `d` is the actual tangent dimension. The audited exclusions are only for **actual strict positive T133 maximizing contacts** on the indicated cylinder tie, in a smooth compact convex essential stationary chamber with ordinary even stability and the applicable odd gap.

| Tie | Effective n covered | Actual d | Closure |
|---|---:|---:|---|
| 11/12 | 25 | 24 | B220, S99j, R311a |
| 11/12 | 26–36 | 25–35 | B218, S99i III, R311 |
| 11/12 | 37–48 | 36–47 | B218, S99i I, R311 |
| 12/13 | 25 | 24 | B220, S99j, R311a |
| 12/13 | 26–36 | 25–35 | B218, S99i II, R311 |
| 12/13 | 37–48 | 36–47 | B218, S99i I, R311 |
| 13/14 | 26 | 25 | B217, S99f/h, R308 III |
| 13/14 | 27–33 | 26–32 | B217, S99f/h, R308 II |
| 13/14 | 34–48 | 33–47 | B217, S99f/h, R308 I |

Nothing here excludes k=11 below n=25, k=12 below n=25, or k=13 below n=26. The d≤47 cap is inherited, not proved in this audit. No assertion is made for arbitrary off-contact pressures or for a padded fixed-ambient minimizer.

## What was independently reconstructed

The new, standalone exact-interval verifier is `replays/midhigh/independent_rows.py`; its full output is `independent_rows.log`. Decimal inputs are rational numbers. Every radical is enclosed using integer square roots at 30 decimal places. Assertions compare interval endpoints, not displayed floating-point values. The printed decimal numbers are explanatory output only. The script contains no imported archive replay code.

It checks:

- all four S99h, six S99i and eight S99j rows: incoming shell ceiling; normal eigenvalue exclusion; the operator ceiling from the Schur endpoint comparison or T134 tangent; ordinary M floor; physical `Sym(MP^{-1})` floor; inverse slope; outgoing complementary denominator; monotonicity sufficient bound; all three quadratic Bernstein controls; and each successive radius/dimension join;
- S99f's three high-ratio normal-compression steps, two tail prices, affine covariance trial and contradiction;
- the R242 finite gamma-sum bounds actually used in S99f and R310, with the 51-term exponential lower sum;
- every R307 post-entry angular row, its six-step initial bootstrap, and the eight R310 bootstrap steps;
- the complete V230 scalar substitution for the three R308 prices, both R311 prices and both R311a prices, including the sign change when the BL coefficient becomes negative;
- G267's final quadratic completion and all three quartic covariance controls on its large-radius branch;
- the five final shell bounds and both d=24 exterior-clock entry bounds.

For the 18 physical/cubic rows, the smallest independently reconstructed cubic control is **0.0002957101444368951** (S99j, k=11, final row, mixed control). The smallest claimed-floor margin is **0.00001977680049690139** (S99j, k=12, final physical floor). These are positive with ample separation from the exact interval widths. They are not estimates obtained by sampling contact geometries.

The final bounds reproduce as follows:

| Block | Final D ceiling | Final a ceiling from exact radius equation | Final L/D ceiling |
|---|---:|---:|---:|
| S99h d≥33 | .210 | .18732 | L<.90T suffices |
| S99h d25–32 | .223 | .21569 at d25; .21160 at d≥26 | L<.90T suffices |
| S99i I | .140 | .1740 | .4269388164921889 |
| S99i II | .230 | .21610 | .4174943003226949 |
| S99i III | .216 | .21458 | .4475413577023178 |
| S99j k12 | .259 | .22307990383389328 | .42074584182590585 |
| S99j k11 | .230 | .2201641706697894 | .43909298511354344 |

In particular the high-dimensional k11/k12 outputs imply the actual R311 hypotheses `D<.235, a<.219, L≤.45D`. The d24 outputs imply the different R311a hypotheses `D≤.260, a≤.224`, with `L/D≤.425` for k12 and `≤.45` for k11. Each final lower reference displacement exceeds the matching upper price. The nearly tight k13 d25 comparison remains strict: the lower coefficient exceeds .229, while R308 III gives less than .228.

## Analytical implications, joins and endpoint checks

**Same residual and same chamber.** T213 transfers the post-position odd gap to `U≤(1+1/σ)R` for the same normal regression error R used by the inverse comparison and the radial shell. S98zzzy §1 supplies the spectral reciprocal chord; G267/T225 then eliminate `R/b²` by Young's inequality. I checked the algebra: with `q=(1-p²g)(1-pc)`, `h=b_-cg`, the coefficient is `δ=qη-h(1+1/σ)p²(Y/g)²`, and the shell ceiling is exactly `[.30+(1+p²/8)/(4·1.531·δ)-1.531h]/[1.531(q-hp²)-.208]`. Both denominators are positive at every use. The normal error is not paid twice.

**Physical cubic.** I read S98zzzx §1 and checked the matrix-to-scalar derivation. The actual bound is on `Sym(MP^{-1})`, which justifies the cross term `tr(MP^{-1} Ucal)≥gb tr(Ucal)`; a floor on eigenvalues alone would not justify that step. The isometric compression gives the three moments with weight P, and scalar Cauchy on weights `P_ii(C_i-gb)` yields (X.1), hence (D.1). The floor iteration uses least eigenvalues of `N≽const·F²` and `F≽b(I+2N)/(2+X)`; it does not square a noncommuting matrix order.

**Scalar continuum, not just endpoints.** The outgoing u(l) is affine. The positive left bracket, positive outgoing denominators and the sufficient bound for increasing the left side with D were checked. For D≥K, lower D first, then d and b. The derivative of the right product in y has the sign stated in S99d; `da²≥1-B`, `t(l)>g`, and the actual B ceiling keep it negative. At fixed K, lowering d,b raises the right factors and lowers the left side. The three positive quadratic Bernstein coefficients consequently cover the entire `0≤l≤e`, not just l=0,e. The tests occur at their genuine lower d and pressure endpoints; no averaged pressure from another tie is used.

**Odd-gap rectangles.** The k13 d25–32 rows use σ=.588 only at b<.28194<.282 and d≤32. All k11/k12 d24–35 rows use σ=.565 only at b<.3074<.320 and d≤35. Larger d uses T214's σ=.5 at n≤48,b≤.38. T222's index `d+2` is exactly `n+1`. R309 invokes σ=.565 only after its trace argument yields d<35; it does not assume that gap on d36–47.

**The a=.241 join is valid.** G267 is proved only for `.14≤a≤.241`. For d≥25 the moment roofs already place a below .241. For d=24, S99j first uses the R310 clock on the branch a>.241. The exact entry ceilings are **.7073006506709145** (k12) and **.8703706208292361** (k11), below its first e values .708 and .871. On a≤.241 the ordinary shell bound applies, including equality. The first cutoff gives a<.233, so every subsequent row is within G267. There is no extension of the shell estimate above .241.

**Virtual centers do not replace actual centered fields.** R307 and G267 keep the true `f=θ−νs` while adding a nonnegative signed functional where the virtual center is smaller. The ratio n remains in the required interval. R308 changes the signed reflection only when `J(θ,1)>0`, and keeps the favorable actual `mν` term. R311/R311a instead bound the ordinary center and use the exact half-reflection. At u=1/2 the relevant quadratic is monotone on the closed interval n∈[1/2,N], so no open endpoint is lost.

**No unrecorded spatial selection.** The two k13 d25–32 angular inequalities hold on the same chamber, so their arithmetic average is legitimate. The later cutoffs are global feedback implications; no position-dependent switch between trial fields occurs. The G267 covariance split at s=1.9 and the polynomial split at s=3.6 concern pointwise scalar inequalities for the same field. The exterior density substitutions cover both sides of r=.35, and the s≤3 / s>3 transport estimates overlap at the continuous endpoint. R242's radial g is continuous at its piecewise joins; its weak drift test uses the actual gradient below A and the upper gradient estimate above A, as stated.

**Vanishing errors.** There is no minimum positive D, L or R threshold. The nonround branch has D>0. If Λ=0, the support even block gives `v=E(1-au)²=0`; thus the support function is constant and the compact convex chamber is a centered ball. This directly closes the zero-Λ branch without needing to divide by Λ or appeal to a strictly positive lower curvature. If R=0, T223 with v≤Λ/2 and its nonnegative Xi term forces Λ=0. The remaining argument is applied only after these round branches are excluded by the strict-contact hypothesis.

## Archived exact replays and inspected outputs

Scripts were copied/fetched into the owned replay folder and executed sequentially with one CPU. No shared source was edited. Every script below exited 0.

| Script and output | Inspected result |
|---|---|
| `R216.py`, `R216.py.replay.log` | Exact CDF/density signs and all six pressure/reference brackets passed. For k11–13 both tie-density signs exceed 1.25e-11. Uses the current R216 pressure-gate version, not R216-h20. |
| `R219.py`, `R219.py.replay.log` | All clock polynomials, initial quadratic floors and all 20 bivariate tests passed. Smallest k13 terminal control: 0.000010015269861191114. |
| `R309.py`, `R309.py.replay.log` | First-coordinate quartic minimum .004867440234012832; all eight bivariate tests passed. Minimum .0001655196865326062. |
| `R306.js`, `R306.js.replay.log` | All seven shape tuples and all six rectangles per minor passed. Across tuples: minima ≥1.45, 6.3075, .18328645595462 for the three minors. |
| `S99h-independent-endpoints.js`, matching `.replay.log` | All 12 controls passed; minimum .0004807036250880097. |
| `S99i-independent-endpoints.js`, matching `.replay.log` | All 18 controls passed; minimum .0008073918162541248. |
| `R308.py`, `R308.py.replay.log` | Three density-polynomial minima positive (last ratio 2.134916671708999e-9); all F,G, tilted lower bounds, ell,d0 and radial remainder bounds meet R308. |
| `R311.py`, `R311.py.replay.log` | Density-polynomial minima positive (last ratio 1.5890131136367863e-9); both actual k11/k12 transport rows meet R311. |
| `R311a.py`, `R311a.py.replay.log` | Density-polynomial minima positive (last ratio 1.81604960319789e-9); both d24 transport rows meet R311a. |
| `independent_rows.py`, `independent_rows.log` | Independent reconstruction described above; completed successfully. |

The transport scripts print some constants without asserting their stated manuscript limits; I checked the actual printed numbers against those limits. In particular R311a's tight G bound at k11 is .16329778869071385<.1633. A script success line alone would not establish that comparison.

## Dependencies and precise limits of this verdict

This local closure audit still depends on the common contact reduction, compact convex essential-factor and regularity conclusions, pressure/reference ordering, and the actual dimension-48 witness cap. It does not prove those global inputs. The relevant geometric foundations include T134's operator tangent, the R193 complementary inverse identity **with R300's mean-shape coordinate correction**, the R245 Gram/square comparisons, T215's translated compression, R296/R303's normal-eigenvalue/Schur comparison, T214/T222's odd-gap theorems, and the R271/S98zzy pointwise-shape reduction. The R306 replay certifies the resulting polynomial minors; it is not independently a proof of the two-atom reduction.

I read the T213 and T223/T225 derivations and the physical-cubic derivation. I reconstructed the local uses of their identities, but did not redo all earlier differential-geometric foundations or every predecessor of the R219 moment-compression theorem. The exterior calculation still uses the analytic R156 curvature comparison, S98zy q-tangent, R192 signed exterior inequality, and V227/V229 moment/transport identities. Their assigned substitutions and joins pass here; underlying universal identities should be covered by the shared foundational audit.

No source repair is needed for these assigned ranges. For a standalone paper, expand the references into three explicit general lemmas: the same-residual reciprocal chord, the physical cubic, and the half-reflected exterior tangent. Preserve the d24 a=.241 split and distinguish physical g from ordinary g0. These are exposition improvements, not a proposed enlargement of any theorem.

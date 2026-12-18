# Independent aperture and support audit for outer ranks three and four

This is a second reading of outer34's new reconstructions, with execution owned under `replays/ten/aperture`. The assigned scope is G074/G084 scalar apertures; the R093 circumradius gates; G076 effective n=15,16; 44 listed R080–R088 long-support rows; S081/S082/S084 and R089/R092 short supports; and the 42 T093–95 spectral-price checks included in the aperture script. It is not an independent verification of every contact certificate in S094/S098.

Outer34 confirmed that all five assigned main scripts were unexecuted and removed their duplicate waiting queue entries before this audit began. Its active original replay was left alone. The source and reconstruction copies, exact original hashes, local path changes and backend changes are in `replays/ten/aperture/manifest.json`. The only bootstrap change to the three unexecuted SymPy scripts selects the local validated GMP rational backend; `.frozen` copies preserve the pre-bootstrap scripts. The interval engine and Node rational engine are unchanged. Shared source files and queue status records were not edited.

**Final scoped verdict: PASS after two reconstruction repairs.** All assigned arithmetic and the additional scalar interfaces passed. No change to an original mathematical source was needed. The original failed logs are preserved: an overly loose exponential majorant and an AST table-reader assumption were corrected in a tail-only continuation. This does not by itself verify the entire S094/S098 arc assembly or replace the separately assigned geometric foundations.

## What was checked analytically

### Interval arithmetic and aperture scope

`independent_apertures.py` implements signed fixed-point interval arithmetic at scale 10^110. Addition, products and reciprocals round outward, including negative operands. The square root includes an upper integer unit. Chi densities use the correct even/odd normalization, a Taylor sum through order 250, and a symmetric enclosure of the first omitted alternating term. Every trial radius has squared half-radius far below 251, so the tail decreases. The CDF tail is deliberately bounded by the larger density-series tail before applying the positive radial/normalization factors. Quantile bisection uses monotonicity, with an explicit error on undecidable steps; it does not select a midpoint on an uncertain sign.

The checked G074 full-arc floors are n=4,…,16 (13 entries), and G084 floors are n=5,…,22 (18 entries). The edge checks are n=17 and n=23; the extension to larger n remains the separate proved edge-monotonicity lemma. The twelve mass cutoffs belong to G074 n=11,…,16 and G084 n=17,…,22. These are pressure/mass restrictions, not exclusions of all nonround contacts.

The original new reconstruction omitted G074's seven upper-knot pressure floors and G084's twelve upper-knot pressure floors. It also omitted the sharper τ34>.6176348 and P<.528617 needed by G076 and the n=4 pressure floor .57659 needed by V061. A separate `aperture-supplement.py` passed checks of these interfaces, the χ4 ratio cap .895753, S081's convex pressure interpolation endpoints and the G076 tail/Taylor reserves. This addition loads only the interval definitions, not the main script's top-level computations, avoiding duplicate runs. The stronger G084 upper-knot floors at τ34 also imply the .5567 (n=5) and .5309 (n=7) interfaces that cannot be read directly from G074's rounded full-arc floors .556 and .530.

R093 uses n=5,…,22, d=n−1, its own 18 (b0,L0) pairs and the general one-axis obstruction. Each polynomial is reconstructed from the formula rather than copied from the old checker. Its scalar interval is [b0,sqrt(n+1)], with sqrt rounded upward; all quarter-cell intersections are covered. Positive Bernstein coefficients certify the obstruction throughout those intervals.

### G076 signed radial comparison

The polynomial reconstruction agrees with the source's signed correction E[(4−u)(t−d−bu)]=−E A(X,X)≤0 and its nonnegative weights w,v. It uses ordinary stability and the original h=1.9 support gate, not a free-line assumption. The covariance quartic substitution y=y0−x has the correct sign. The source U0 and L0 inequalities are tested directly.

The Taylor recurrence follows from rL′=(n−r²)L, with degree 14 and the listed y=2,…,7 seeds. Both L approximants and both pressure endpoints are tested because the cleared Q is separately affine in those variables. For r≥7.5 the negative replacement is the source's −.0006; the added supplement checks max L<2.3, r³L<.041 at 7.5, its decreasing exponent, positivity of the remaining w term and the combined Cauchy/seed error below 10^−6. No unchecked tail extrapolation is substituted.

All ten radial intervals from 1.9 to L0 are present. Test I is precisely the three angular Bernstein coefficients on u∈[h,r], after positive rescaling. Test II uses A0>0 and 4A0 C0−tZ²>0 to make the discriminant negative. The degree-64 radial coefficient transform is exact and has a common positive denominator, so checking the integer numerators suffices. The two effective ranks are **n=15,16**, tangent d=14,15, on the χ3 contact arc only.

### The 44 long-support rows

`support-all-strict.js` retains rational pairs in every comparison. Decimal conversion is only for output. Its quartic, curvature cap, U bracket, rolling inequalities, variance polynomial, variance-error square and four endpoint hinge tests agree with the source formulas. The four polar tests cover [0,z0], [z0,1.6], and the whole [1.6,∞) through positive translated coefficients. Both pressure endpoints are tested with the same source row.

The nonuniform variance branches matter. R081's n=8 row beginning .637 uses the variance polynomial only for U≥2.925 and the lower interval [2.837,2.925] separately. The quadratic on that lower interval is increasing, so its endpoint test is legitimate. R087's n=6 row beginning .542 instead separates U≥1.9 from the lower interval and uses the source completed-square estimate there. The script includes both exceptions. For other rows the possible square loss from using the upper pressure is compared to the exact rational variance margin, not to rounded displays.

The source-to-row map is `support-all-locators.json`. The supplemental table matcher compares all sixteen numerical parameters of each row to its actual Markdown source table. The 44 rows are exactly 8 R080 + 3 R081 + 3 R082 + 3 R083 + 3 R085 + 6 R086 + 12 R087 + 6 R088. This does **not** include the two R082/R79a prose supplements or R080's isolated n=7 covariance shortcut. Whether those extra historical rows are needed is left to the outer34 coverage ledger; this report does not silently claim them.

The geometric R071–R079 long-pole derivation is the separate `longpole` audit's premise. These 44 checks validate the downstream substitutions and signs; they do not replace that derivation.

### Short-support engines and signs

The univariate Bernstein helper and the bivariate G070 helper have the correct binomial transforms with positive factorial denominators. The second-triangle substitution x^i v^j→y^i w^(2i+2−j) agrees with dividing the same original bracket by z² rather than t²; each exponent is explicitly checked nonnegative. Both triangles include their edges and zero limits. The sign names of these triangles must not be mistaken for positive/negative normal components.

S081's unconditional check reconstructs all eight h=1.59,…,1.90 rows and both endpoint tests for uniform h=1.58. It tests P0,Q0≥1, the D0 lower bound, and the quadratic discriminant on both halves of [0,h²]. The angular check uses exactly three h=1.65 rows and adjacent convex-majorant endpoint pairs A/B, B/C, C/D. Positivity of h is tested separately. On the adverse normal sector, q f′(z)≤100 follows from q≤100(1−z²) and (1−z²)f′(z)≤1; the latter is immediate from the decreasing positive coefficients of the truncated arcsine derivative. Thus this row needs circumradius at most ten for arbitrary axes, while mirror axes need no such adverse-sector bound.

S082 uses h=0 in the angular identity and the physical normal range [−1,1]. The positive sector is worst because a≥s≥0, b>0 and p>0. The eight rows use the larger series tail factor 7/5, valid since 2.15²/19<2/7. No circumradius hypothesis is needed here.

S084 uses f(z)=z and the **signed** Jacobi bracket. With h≥0, take q=0,p=.85588,M+ for z≥0 and q=150,p=.785,M− for z≤0. The source's circumradius 12.7 and b≥.50 imply q≤(12.7−.50)²<150. Both pressure endpoints, both normal signs, both triangles and the entire six-row table are present. The source's h/[t³(1−x)] lower bound is tested separately, so the curvature substitution has its needed sign.

R092 reconstructs all eight χ4 support rows and explicitly checks a/s≥1 and a′≥1, in addition to the two-triangle coefficients. The 1.5 tail factor uses R²/23<1/3. These are all-rank short-support statements with the displayed pressure and p≤.895753 assumptions; no upper support bound is supplied or needed. R089's four separate rows retain both normal signs and p=.785 on the adverse side, with their own p+ and b+ endpoints. Only its first two rows are needed by T094, but all four are included in the assigned reconstruction.

### T093–95 spectral-price interface

The aperture script extracts each source row literally from the three archived radial scripts, without executing those scripts. It separately checks all 42 spectral-price rows, which the radial scripts do not test. It uses each rank's U* and Bn, the fixed tangent point τ=.6, the positive-root branch of F and its derivative, the quadratic remainder C, and both affine-price coefficients. Every sufficient inequality is decided by an outward interval sign. The application of that spectral estimate and its underlying matrix hypotheses remain those of the source notes/shared spectral audit.

## Execution ledger

Main sequential runner: `replays/ten/aperture/run-owned.py`. Read `status.json` for completed jobs only. A growing `.out` is not a pass. The additional supplement ran after the main queue and exited zero. No original proof or queue status was changed.

| Reconstruction | Scope | Status |
|---|---|---|
| independent_apertures.py | G074/G084, R093, V061/G076 seeds, Taylor reserves, 42 spectral prices | Original exit 1 at an overlarge Taylor majorant; all preceding checks passed; corrected tail completed below |
| support-all-strict.js | 44 downstream long-support rows | PASS, exit 0 |
| G076-independent.py | n15,n16 signed radial signs | PASS, exit 0; 5,330 coefficients per rank |
| S081-independent.py | 8 unconditional rows + 2 h1.58 endpoints | PASS, exit 0 |
| S081-S082-S084-independent.py | 3+8+6+8+4 short-support rows | PASS, exit 0; all 29 rows |
| aperture-supplement.py | omitted scalar interfaces, G076 tail, 44-row source matching | PASS, exit 0 |
| independent-apertures-tail-v2.py | corrected V066 Taylor check and all 42 spectral prices | PASS, exit 0 |


## Repairs, numerical evidence, and remaining boundaries

1. The original reconstruction replaced the source V066 derivative factor e³/50 by 21/50. This gives 5.103786205235…·10^−20 for the squared-zero remainder and therefore fails the claimed bound <5.1·10^−20. The source itself uses e³/50 and has no error here. The corrected tail certifies e³<20.1 using the positive Taylor sum through index 30 plus twice the next term; 201/500 gives a valid bound below 4.886·10^−20. The original assertion failure remains in `independent_apertures.py.out`.
2. The original AST reader expected a top-level `ROWS` assignment in every source. T093 and T094 instead place literal tables in `For.iter`. The first tail attempt stopped before any spectral-price test. The v2 reader admits only literal lists with the expected eight-entry parameter row and asserts exactly 10,14,18 entries. It executes no archived radial code. All 42 price tests pass the source's **1.9·10^−7** margin, including T093 line 53. Minima are 2.0383635461·10^−7, 2.0552723551·10^−7 and 2.0232333699·10^−7 respectively. No numerical threshold was weakened.

Further completed evidence:

- R093's 18 circumradius gates have coefficient minimum >2.6270638072·10^−5.
- The true V061 knot signs are separated on both sides: the upper endpoint's smallest positive density gap is >3.11229·10^−34. Its seven normalized Gaussian seeds and all twelve G076 seeds pass their exact bounds.
- The 44 long-support rows all match the full numerical parameter rows in the original source tables. Their exact variance, covariance, rolling and hinge tests pass, including both nonuniform variance joins.
- G076 has 5,330 positive Bernstein coefficient checks for each of effective n=15 and n=16. The independent total Cauchy/rounding error bound is <1.961·10^−7, below the available 10^−6 budget. Its tail reserve and P<.528617 input pass.
- Among the short-support checks, the tight S081 angular row has triangle margin >.00089854; S084's minimum is >.00114047; R089's tight second row is >.00082199. All required sign and monotonicity hypotheses are separately checked.
- The added seven G074 and twelve G084 upper-knot floor gaps exceed 6.97871·10^−6 and 4.07945·10^−7 respectively. Additional T093 floors at mass .638, T094 floors at .630, T095 floors at .6176348, V059/V062 floors at .628, and the χ3 pressure ceilings at .630,.638,.646214 all pass. S081's four convex-majorant endpoints and its second-derivative sign inputs pass as well.

All live processes owned by this audit have completed. `status.json` and `tail-status.json` remain the historical execution records, including the failures. `final-summary.json` identifies the completed repaired chain without overwriting those histories. The exact source-copy and result hashes are recorded in the manifest. The geometric attainment, ordinary stability/regularity, edge monotonicity and full arc/contact union remain the other auditors' responsibilities; no new claim acceptance follows from these scalar checks alone.

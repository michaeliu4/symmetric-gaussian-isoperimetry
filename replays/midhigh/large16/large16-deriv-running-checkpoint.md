# R294/T207 inherited k16 derivative certificates

Audit owner: midhigh. Date: 17 December 2026. Fixed original ref `base-edition`. Owned execution folder: `replays/midhigh/large16/`. Sources and earlier reviews remain unchanged.

## Status and precise scope

**The full derivative catalog is not yet independently replayed.** The primary code and analytical reductions examined below are coherent, the listed completed calculations pass, and the long serial calculations are safely running with durable logs. No failed mathematical certificate has been observed. Archived successful outputs are preserved as original evidence; unexecuted rows are not being relabeled as independently verified.

R294 needs actual strict positive T133 16/17 contacts of effective n=28–48, hence tangent d=27–47, under the stated essential compact convex, stability, moment and spectral hypotheses. The original T207 sublemmas often claim the larger n=18–48 range. The restricted continuations described below prove only the range needed by R294. The global contact construction and permission for spare-line stability remain shared premises.

The original, unmodified T201c 104-invocation queue is active. Thereafter a resumable large-range queue runs the remaining 1,465 jobs, including a difficult T201c pilot and 1,464 inherited invocations/grid calls. The exact live count is obtained with:

`python3 replays/midhigh/large16/run_all.py --status`

The durable resume entrypoint is the same file without `--status`. It refuses to start a duplicate while either recorded supervisor is active. Each successful JSONL entry is reused on resume. The active supervisors at launch were PID 79940 (priority) and PID 82427 (serial continuation watcher).

## Ownership coordinated with the other auditors

- This report: T201c; Transport T202 and B200; R196–201; T192–200 including the corrected T199b row; T203–206.
- `full_cap`: Rank R202-low's 167 R201 invocations, Rank R202's 99 invocations, T208–210, R203 analytic outer tail, and R294 carrier/assembly interfaces.
- `tie14`: B196 pure/mixed and B201–203 derivative joins.
- `tie16`: n17–27 moving-frame programs, R194a selector, G246/R292/R292C and its stated mean/tail certificates.
- `spectral`: remaining G213–242 spatial certificates.

In particular the present R201.out queue and full_cap's R202-low.out queue use the same executable but different argument lists and domains. The two pressure amendments are distinct: the Rank R202 short tent and the Transport T202 ramp with plateau. Neither is substituted for the other.

## Completed calculations

| Package | Coverage | Independent replay |
|---|---|---|
| T202.cpp | x≥.38, z≤.65, 0<s≤2.4 | PASS; 36,922 visits, max depth 10, all 26 radial records match |
| B200-finite.cpp | same support/angle, 2.4≤s≤2.65 | PASS; 716 visits, depth 4, both records match |
| B200-tail.cpp | same support/angle, s≥2.65 | PASS; 1,440 visits, depth 3, all eight records match |
| coverage_checks.py | T201c invocation generation, inherited label inventory, distinct margins, power brackets | PASS; described below |
| T201c.cpp | mixed wedge, 1≤s≤1.14, .25820≤x≤.38 | ACTIVE; completed entries are individually logged and currently match the original first five fields |

The first three executables use Q32 directed integer arithmetic, checked positive denominators, corrected integer square roots and rational power brackets. They compiled with `/usr/bin/c++ -std=c++20 -O3 -ffp-contract=off`; assertions remained enabled. The local standard-header shim only replaces unavailable `bits/stdc++.h`. No polynomial or domain was changed in these completed programs.

## Analytical reduction before the finite calculation

### One differentiated physical field

I checked amended T207 §§1,4,5 against R294. The common threshold starts at x=.25820, whereas the support blend starts at .25; the nonempty gap above `1/sqrt(15)` uses the already changed offset slope with the still constant threshold. The V176 height lift and T201 wedge are disjoint. The V176 angular primitive persists after the height lift vanishes. T176's pure withdrawal is kept on the left; it is not the older unmodified pure field. The T175 U shift is retained when its s or z partial is nonzero.

The local selector is over whole jet inequalities of this single field. Its Gauss substitution is pointwise; the Gauss identity is integrated only once globally. None of the singleton certificates licenses separate integration on angular/support/radial subsets or an additional `.012G`/`.03475G` credit.

### Why the moment reduction covers arbitrary spectra

G208 constructs an upper off-slot spike R and low node h with nonnegative counting weights at 0,h,R matching count and the first three power sums. Its zero weight satisfies exactly

`n₀ R h² = Σ (R−r_j)(r_j−h)² ≥ 0`.

For a positive affine diagonal, the fourth derivative of `(q₀+q₁r+q₂r²)²/(L+Br)` is nonnegative. Cubic Hermite interpolation at 0,h,h,R is therefore a majorant on [0,R]. Summing fixes the majorant by the four moments; support ordering gives inclusion of the aggregate ellipsoid. This permits arbitrary indefinite couplings of the allowed aggregates. It does not assert that the physical spectrum has two positive atoms, nor does it handle an arbitrary hinge diagonal without further work.

The T192/T194/T198 family supplies that further work: its completed slot residual is bounded by a degree-three low and degree-six high matrix polynomial, with matched moment defect. Detached caps are true upper supports, while physical R,h remain in the moment sums. The cap .29 is used only when the lower R enclosure is below .249 and its radius is at most .02; hence actual R<.289<.29. The .18 branch is used only when the entire R enclosure is below onset and the high polynomial is omitted.

The alternative R196 perspective-chord proof is sound. After subtracting the tangent at h, the remaining square is `(y−h)² q_y²/D_L(y)`. Dropping the nonnegative quadratic denominator term raises it. Quadratic-over-positive-affine is convex in the positive-semidefinite order, so its chord on the **physical** interval [0,R] gives a degree-three majorant. The only excess over the virtual value is the stated nonnegative endpoint term at R. This alternative already simplifies many boxes; its costs are never added to the separate Hermite-defect proof.

Free dual maps fitted at box centers are arbitrary constant linear maps, not certified numerical optimizers. Every chosen map is reinserted into the interval-enclosed quadratic on the whole box. A failed denominator or a failed minor causes subdivision or failure, never acceptance. Positive C is checked for mixed completion; pure/zero-C cases use the exact difference-of-squares polarization instead.

### The T201 wedge increment

I rederived the local change from the same differentiated field. With `D=1−bsx` and `ΔP=k(2h−k)/(sD)`, the scalar quantity `h²/D+sP` is unchanged when h becomes h−k. Writing `W=ΔP/s`, differentiating ΔP and subtracting the two height-gradient squares gives exactly T201.2. In particular the singleton increments of C,J,Dx arise from

`d_t (dot k·v)(2 dot h·v−dot k·v)`.

The signs in the source's negative-E convention agree. The physical height h, not the virtual moment node, is differentiated. For an all-distinct jet only `W K_i≥0` survives, so its earlier sign is preserved. W is nonnegative because 0≤k<h on this support. No derivative of a spatial clip is taken.

The wedge has six affine arms and vanishes on every outer face. Its one-sided values match; max/min Lipschitz derivatives agree in tangential directions almost everywhere on equality sets. There is no omitted distributional boundary term. Outside Δ≤.08, use the unmodified T200/T199 tests, including T199b for row 101; do not apply those tests where the wedge is active.

### Independent wedge argument generation

`coverage_checks.py` reconstructs the initial two angle bands, six minimum arms, four radial intervals, two skew branches and two hinge branches using exact fractions. It derives the four radial k caps from the two radial arms, applies each arm's implied x/Δ restriction, uses the overlapping radial cut at 1.04355/1.04356 and the skew inequalities, and discards only empty intersections. Exactly **104** nonempty chamber labels result. Every archived decimal input, after the program's 1e−12 expansion, contains the corresponding exact rational restriction. Thus the 104 count is not accepted merely from a prose statement.

The same script verifies all expected integer sector labels in the inherited tables: R196 104, R197 52, R198 216, R199 162, R200 504, R201 196 and T206 112. R199's low-angle omission of its final support arm is justified by z>.14/.30; the other products are complete. R200 requires the common suffix `900000 3.4 2.5 5 1.55 .5`, which is present in the durable manifest. T199 row 101 is routed to T199b.cpp; the other rows use T199.cpp.

### Transport T202 and the unbounded B200 continuation

The rank-one repair is actually included: T202 tests both ramp cases. When the ramp is partial, the slot cap .973 gives the required loss control. When the full ramp is present, its positive radial derivative pays the high-arm loss. The angular cross term is paid before the support determinant, and the own-slot/off-slot hinge costs share the same support cap. Both offset endpoints and both Q endpoints are checked because the predual inequality is affine in those variables; the support dual may then be chosen separately at each corner.

At s=0, the canceled arm ratios are used before interval evaluation. This supplies a continuous coefficient test at the closed endpoint, rather than dividing by zero. At s=2.65, the high arm becomes constant and the P increment remains a **constant plateau**. Above it B200 uses u=1/s, retaining the plateau's angular derivative at order u. Its tested interval `[0,.377359]` contains `[0,1/2.65]`. The products `(u+c_d)uH²`, `(u+c_d)uG²`, `(u+c_d)uHG` have the stated limits at u=0; no finite s cutoff replaces infinity. The actual clip metric is bounded upward by `1+c_d/u`, and this stronger debit is used consistently in all three products.

### Distinct slots and high-support geometry

I independently evaluated the elementary all-distinct margins for R196, R198, R199, the three R200 radial sectors, T202/B200 pure support, and both T206 quadratic regimes. All are strictly positive after the single `.006+.04675/3` charge. The smallest of these explicitly recomputed margins is approximately **.0017781207090150786** in T206's second unrestricted quadratic. Successful singleton runs do not substitute for this separate check.

For the T204 geometry used by the B201/B203 seam auditor: mixed t≤.5,R≤.73 gives p≥.2171>45(.069)²; `x≤t³+R(1−t²)` and `.04+.34t²−t³≥0` imply R≥.34. Further `1=h z/a+t(t−h)+R(R−h)≥h(z/a−h/4)` excludes h≥.29 when z≥.925,a≤.25. The pure cap .712 is weaker than the derived .691; it gives R>.103, and the cubic bound at x≤.452 gives p>45(.075)². The same h inequality excludes h≥.28. These apply to the nonnegative cubature as well as integer spectra. The pure/mixed polarization `f±=(1±C_a)/2` is exact for every real C_a and uses no division by C_a. This analysis was communicated to tie14; its numerical seam replays remain under that owner's report.

## Arithmetic and source integrity

All 18 affine programs share byte-identical A arithmetic from `struct A` through the vector declarations (SHA-256 prefix `8f942fa002846dcc`). It is deliberately **binary64 affine enclosure arithmetic**, not exact rational arithmetic. I checked the error formulas against T192's accounting: central and linear rounding is charged to the width, all omitted products are in the nonlinear radius, reciprocals reject relative radius>.90, and the final shifted 2×2 minor comparison includes its last rounding allowance. No fast-math or contraction flag was used. Center-fitted duals and congruences may be arbitrary binary64 constants; only their re-enclosed sign tests certify a box.

The Q32 programs instead perform their acceptance arithmetic in directed integer intervals, with 128-bit products, positive reciprocal guards and corrected roots. Float midpoint choices nominate dyadic support slopes; they do not accept a sign. The decimal constructors in these programs are used with the recorded finite-decimal constants, and their rational-power helper distinguishes the two denominators 10 and 50 in its cache.

The R198 power constants were independently bracketed by exact rational integer powers. Their relative ±4e−16 intervals contain `1.75^.18`, `1.75^−.70`, `1.015^1.82`, `1.18^1.82`. The degree-30 remainder `.372^31/(1−.372)` is below 1e−13. T197/T201's degree-15 remainder at the right shoulder is below `.14^16<3e−14`. Thus those fractional powers are not uncertified library calls in the acceptance calculation.

## A justified restriction for tractability

R292 §1 derives **a≤.22039** from R184/R195 and d≥26 before its spatial test. It does not use R294 or any of these derivative certificates. This bound is valid on the entire R294 n28–48 task. The original affine programs instead admit a<.24992 (T192 .253421), a substantially larger search domain.

The owned `*-large.cpp` variants change exactly one pruning comparison to `a.lo()>A(.22039).hi()`. The original source is preserved beside each variant. A box is discarded only if its certified a lower bound exceeds an enclosure of the true cutoff. All fields, coefficients, polynomial degrees, seed arguments, subdivision weights, pressure ranges and error arithmetic remain unchanged. This is a valid domain restriction for the task, not a correction to the broader source theorem.

`remaining-large-manifest.json` contains 1,465 jobs: a separately labeled hard T201c pilot, then the 1,464 inherited invocations/grid calls. It retains each original expected output for provenance but does not require identical counts after additional empty-box pruning. `remaining-manifest.json` preserves the broader original list. The narrowed pilot has not yet executed; no speed improvement is claimed until its runtime is observed. The already active original T201c queue is left in place and preserved.

## Durable continuation and remaining risk

The exact continuation files are:

- `run_all.py`: safe durable entrypoint and `--status` command;
- `run_priority.py`: completed Q32 packages and resumable original T201c104;
- `T201c.replay.jsonl`, `priority.log`: exact inputs, exits, outputs, runtimes and count matches;
- `run_remaining.py`: one-worker, idempotent narrowed continuation;
- `remaining-large-manifest.json`, `remaining-manifest.json`: exact program/argument/version/scope map;
- `remaining.replay.jsonl`, `remaining.log`: append-only results and progress once the continuation starts;
- `coverage_checks.py`, `coverage_checks.log`: the independent finite coverage and elementary comparisons above.

At the checkpoint there were no failures. Initial completed affine rows matched all five archived non-time summary fields. Machine contention made some wall runtimes 15–20 times their CPU times; the unrestricted serial catalog could take hours. The parent was alerted. The process is intentionally allowed to continue unattended, with successful rows reused rather than rerun. Until all required narrowed rows return success, the R294 derivative conclusion remains **conditional on the unreplayed finite checks**.

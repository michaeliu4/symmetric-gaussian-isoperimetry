# Non-affine comparisons at the 16/17 contact

The corrected reciprocal tails and the other listed checks pass for their stated local domains. The common contact, moment bounds, geometric reductions and final integration are separate parts of the proof. These runs test the C++ comparisons and selected mathematical interfaces for effective dimensions 28–48. They do not establish a new theorem independently of those premises.

## A correction required for the proof

For radius at least 2.65, the high-arm height is constant. Its value in the mixed derivative is

    H = 1.28 − .35 × 2.65 × (1 − .125 × 2.65) = 42223/64000 = .659734375.

The expression in the original T208 line 209, T209 line 213 and T210 line 221 evaluated the whole right hand side as a scalar before constructing a Q32 interval. This also affects the earlier reciprocal-guard copies. Their constructor first rounds to multiples of 10⁻⁸. Either resolution of this half-grid tie misses the desired value by 21.47483648 Q32 units before the outward conversion, which extends by at most one unit per side. A successful old transcript therefore does not justify that enclosure.

Use [the corrected sources](corrected/) and [the monitored runs](results/). The generator [repair.py](repair.py) takes the frozen originals under `src/` and makes one substitution in each. It encloses the four decimal inputs separately, exactly as in B200-tail. This keeps the actual height difference in both the cross coefficient and the squared term. The mathematical field, reciprocal chart, seed boxes and tests remain unchanged. The exact value multiplied by 2³² is 2833537564.672. A separate computation in `../reciprocal/` uses its two adjacent integers. The corrected runs cover the same 42 records and 78,282 visits as the originals. Visit counts alone cannot establish the correction.

## Reproduce

Use a disposable copy of the entire audit bundle. From this directory, with Python assertions enabled, run

    python3 -B verify.py

This checks the saved records, matching source and transcript hashes, every power bracket, expected seed indices, guard diagnostics, and selected arithmetic interfaces. For a fresh end-to-end computation start with

    python3 -B repair.py
    python3 -B radial.py

The second command requires SymPy and NumPy. The recorded versions were 1.14.0 and 1.26.2 under Python 3.12. It regenerates the original three radial tables and checks their enclosure by a second coefficient formula. It uses the same input polynomials as the primary generators. The generated tables and hashes are included.

For a serial Linux replay with Docker and the pinned GCC 14 Bookworm image already present, run

    sh linux.sh fresh
    python3 -B verify.py fresh

The script disables networking and restricts the container to one CPU. Set `DOCKER` to the path of the Docker CLI when necessary. For a native replay use

    python3 -Bu run.py fresh-native
    python3 -B verify.py fresh-native

The native driver uses g++ on Linux. On macOS it uses Apple c++ and the saved standard-header shim under `replays/tie14/joins/shim/`. The compiler must support C++20, signed 128-bit integers, the requested floating-point environment and the configured sanitizers. To check a subset, give the output directory and then the same names to both scripts, for example

    python3 -Bu run.py tails T208 T209 T210
    python3 -B verify.py tails T208 T209 T210

The logs in `results/` came from GCC 14.3 on Linux AArch64. The first Linux attempt to link T205 failed for lack of disk space. No T205 sign was taken from that attempt. The three programs marked Mac below were completed with Apple Clang 16 on arm64 macOS in `results-macos/`. Both environments ran on the same physical Mac. The current Docker wrapper uses a temporary in-memory build directory. The driver expects zero power calls for T205, whose radius is always below one. Its positive-sign checks still run.

## Recorded scope

Each entry gives the number of output rows, coverage visits and deepest reported split. The last column is the smallest positive value observed at the indicated final scalar test in Q32 units, including successful subchecks on parents later subdivided. These are diagnostics for that test only. They are neither geometric stability constants nor margins for every inequality. R194a and the binary64 programs use different tests.

| Program | Run | Rows | Visits | Depth | Positive Q32 minimum |
|---|---|---:|---:|---:|---:|
| T208 corrected | Linux | 12 | 2,856 | 8 | 322851 |
| T209 corrected | Linux | 18 | 2,634 | 9 | 374851 |
| T210 corrected | Linux | 12 | 72,792 | 16 | 20460 |
| T202 | Linux | 26 | 36,922 | 10 | 78841 |
| B200-finite | Linux | 2 | 716 | 4 | 7290560 |
| B200-tail | Linux | 8 | 1,440 | 3 | 340768 |
| B196-pure | Linux | 187 | 23,215 | 25 | — |
| B196-mixed | Linux | 98 | 166,366 | 30 | — |
| B201-pure | Linux | 55 | 17,319 | 19 | — |
| B201-high | Mac | 30 | 1,973,392 | 29 | 5 |
| B203-high | Linux | 20 | 5,712 | 9 | 211355 |
| T203 | Mac | 30 | 1,430,194 | 32 | 131 |
| T205 | Mac | 78 | 106,680 | 13 | 18479 |
| R194a | Linux | 6 | 88,258 | 30 | — |

All 582 non-clock records agree with their historical counterparts. The total is 3,928,496 visits. T203 and T205 also appear in the affine team's manifest as separate integer jobs. Do not count them twice for coverage. Their purpose here is the independent arithmetic audit described below.

* T208, T209 and T210 check the three mixed tails in the supplement at radius at least 2.40. Reciprocal cells through .377359 include zero and apply through 1/2.65. The cell starting at .377358 covers the other side through 1/2.40. T209 retains the angular primitive charge. The low-angle slot and hinge caps follow from the displayed inequalities in T192, T209 and T210 using d≤47. In particular a slot m forces x≥m³+(1−m²)^(3/2)/√46, increasing for m≥1/√47. Substitution of .56 and .69 excludes them for x≤.25820 and x≤.38 respectively. On either range the bound on the hinge sum follows by multiplying the increasing g(y)/(y−.09)² by y(y−.09)² and summing, with zero contribution at y=.09.
* T202 and both B200 programs check the mixed small-support region .25≤z≤.65, x≥.38 through radius 2.40, to 2.65 and to infinity. Both pressure-ramp choices enter each domain. The pure high branch at z≤.25 uses the separate scalar estimates in the T202 and B200 notes. No finite cutoff replaces the infinite tail.
* B196 covers pure support and the specified large singleton slots at radii at least 1.32. B201-pure fills the high-angle pure band from 1.14 to 1.32. The precise support restrictions are in `reports/16-joins.md`. B201-high and T203/T205 use the six slot bands indexed 0,1,2,3,5,6. Index 4 resets the slot to zero. B203-high only uses 5 and 6, hence t≤.50. Complementary seam and interior affine jobs are separate.
* R194a uses a decimal mesh of 10⁻¹⁰. Its six strips include index −1. The 44,132 leaves comprise 6,329 infeasible boxes, 1,788 first-option proofs and 36,015 second-option proofs. The minimum second-option bound is 11155×10⁻¹⁰, above 10⁻⁶. Each strip satisfies the full binary tree identity. The coordinate reduction in `reports/selector-check.md` is needed for the one global disjunction.

## Arithmetic and limits

For each of the ten Q32 programs the driver preserves the signed tests, uses explicit bounds before both product and reciprocal narrowing from signed 128 to 64 bits, and checks that every conversion to the decimal grid is within 10⁻⁵ of an integer after scaling by 10⁸. This last diagnostic catches the erroneous half tick. The decimal constants still require the intended input values to be the displayed grid values. Positive reciprocal denominators are checked by the source. Products use floor and ceiling by arithmetic right shift in C++20. All integer square-root seeds are corrected by integer comparisons. For a nonzero power call on x/2³² with exponents k/n of 7/10 or 91/50, the two returned integers a and b must satisfy

    a^n (2^32)^k ≤ x^k (2^32)^n ≤ b^n (2^32)^k.

The Python check uses unbounded integers on all 2,210 recorded cache insertions. Each denominator identifies a unique exponent pair and the input is the other cache key. Zero maps to zero directly. The two delayed powers at 1.015 and 1.18 receive separate checks. No accuracy guarantee for the floating power proposal is needed. The source still supplies the support reduction and the certificate formulas.

For B196-pure, B196-mixed and B201-pure, the independent radial check expands the coefficient of t^j in (u+vt)^i(1+t)^(n−i) by binomial convolution. In the ratio the binomial factors cancel. The denominator controls must be positive. Cross multiplication checks each rational coefficient against the interpolated endpoint enclosures for both bounding polynomials. This makes 29,760, 75,600 and 8,352 tests respectively. The grouped endpoints suffice by convexity of the rational Bernstein representation and affinity of the pre-elimination form in the radial entries. The last B196 endpoint 100 denotes infinity. The transformed variable reaches zero.

The binary64 tests use round-to-nearest with one outward step on each basic operation and a positive-denominator assertion on reciprocation. Exact-zero expansion and cube padding are those in T178 §4. The relative cube factors dominate three roundings, including the multiplication by the factor. The absolute padding points outwards. Every geometric split in these programs uses a strict interior midpoint, shared by both children. The Newton cap used in these programs is conditional on its checked inequalities. For fixed lower w and upper S the function y³+(w−y²)²/(S−y) has derivative (3y−D)(y−D), D=(w−y²)/(S−y). On the tested branch yS>w and y²<w this is positive. For larger y with y²≥w, the continuing lower bound is just y³. A floating nomination alone cannot lower the cap.

All builds keep assertions on, disable fast math and contraction, and enable signed-overflow and floating-cast checks. The guard probes nearest-even rounding and gradual underflow before and after execution and rejects invalid, divide-by-zero, overflow or underflow status. Five deliberate faults per executable include a rounding-mode change. All 70 were rejected. The name `AFFINE_GUARD` in the saved diagnostics comes from the shared environment header, not from the arithmetic used in these programs. The checks assume correct compiler, library and hardware behavior and an uncleared floating environment during the monitored computation. They do not export every terminal inequality or verify all analytic reductions. No formal or independent-hardware verification is claimed.

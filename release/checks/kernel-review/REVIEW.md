# Directed kernel and root coverage

17 December 2026. Independent check of the rank-16 comparison on effective dimensions 28–48. Source hashes and the ordered generated-code digest are in [audit.out](audit.out).

**Verdict.** The affine bounds and the strict matrix test are sufficient under the execution hypotheses in [method.tex](../affine/method.tex). I found no lost input chamber in the generated arguments. The original receipt parity formula would have rejected valid T205 rows. For the two integer grids, use the separately guarded arithmetic described below. I verified the corrected formula in [verify.py](../affine/verify.py) and the corrected spelling of the rounded inversion threshold in the method. Neither change modifies the calculation. This report concerns the kernel, the root sets and the interpretation of acceptance. It does not certify a completed Linux run. For that verdict require the full receipts and successful final reconciliation.

Use Python 3.10 or later with assertions, a C++20 compiler and the adjacent affine folder. From this directory run

    python3 audit.py
    python3 dyadic.py
    python3 grid.py

The first test compares independent rational constructions with the supplied argument list. When the original source directory is present it also checks the individual source digests. The second compiles [probe.cpp](probe.cpp) against the actual headers, uses a temporary executable and compares the binary64 results with exact rational expressions. I used Apple Clang 16 for this small test. The third checks the companion [macOS grid results](../additional/results-macos). The Linux runner uses a separate compiler and library stack. Its machine record names AArch64, the same instruction architecture as this host.

## Range and seed reconstruction

The upper and lower aperture guards use only the positive-contact moment and R184 bounds. Put \(d=n-1\), \(y=a/b\), with \(.25083\le b\le.25342\). If \(a\le.1431\), then \(da^2+ab\le.998712072<1\). If \(a\ge.21727\), then \(y>.84\) and
\[
 da^2<1.291-.95(y-.84)<1.27451614
 <1.2745688283=27(.21727)^2.
\]
The second inequality uses the R184 line continued above .87. Its two successors start strictly below it and decrease faster. This proves the narrowed domain using \(27\le d\le47\). It gives no license for the same restriction in the broader statements of earlier programs.

I reconstructed the seed families from T192–195, T197–201, T203–206, R196–202 and B201, using the local primary code for branch meanings. [audit.py](audit.py) pairs each required rectangle with one containing supplied root for the correct executable, label and hinge branch. It allows only \(9.98\cdot10^{-13}\) of the nominal \(10^{-12}\) outward expansion. The other \(2\cdot10^{-15}\) exceeds the combined conversion and expansion error for the listed inputs. The unsplit sixth coordinate contains the full pressure interval.

| Family | Distinct affine roots | Essential joins |
|---|---:|---|
| R196–199 | 534 | Angular cuts at .25, \(1/\sqrt{15}\), .25820, .30 and .38. The padded active and inactive charts overlap at the irrational cut. |
| R200–202 | 966 | 504 R200, 196 R201, 167 R202-low via R201 and 99 R202. Label 11100 moves to the reciprocal chart. It is covered once. The shoulder cuts are .892 and .90. |
| T192–195, T197–200 | 90 | Virtual height cut .16, slot cut .50 and support cut .90. T199 row 101 uses T199b. T200 includes 24 extra outside-wedge roots. |
| T201c | 104 | Both angular bands and six possible minima. Exact intersections of the two radial arms bound each wedge height. Both skew branches use their corresponding radial restrictions. |
| T204, T206 | 138 | Mixed and pure supports, including T206's .0071 change in the support variable. |
| B201-seam, B203-seam | 22 | Radial intervals 1.14 through 2.40, split at 1.32 between executables. |

There are 1,854 distinct affine roots, a repeated T201c pilot and two Q32 grid jobs. In particular the pilot adds no new coverage. The T204 estimate of the pure-support angular coordinate uses the centered third moment. The cubic bound alone at \(p_*(.96)\) gives about .4602, so my first trial using it for .452 failed. The applicable T204 inequality is
\[
 x\le .25(1.125)/z+(1-z^2/1.302)^{3/2}.
\]
Squaring after checking the sign gives the two claimed .452 and .510 bounds. The mixed spike at .925 is below .72901, as required by the actual .73 seeds. The weaker printed .729 endpoint is insufficient. The script also checks T192's initial two small-slot bounds, the T200 support argument and the detached caps.

The initial rectangles and all splits are closed. The common rounded interior split belongs to both children. The extra guard aborts on a stalled split. For each target point the chosen one-sided formula is needed only in its chamber, even if padding crosses a knot. Pruning based on an upper or lower bound is applied to that extended formula. Overlap does not require interpolation between different definitions.

## Affine operations and sign decisions

Assume ordinary IEEE binary64 bit layout, nearest rounding, gradual underflow, correctly rounded decimal conversion, no excess precision, contraction or reassociation, and no overflow, invalid operation, inexact underflow or division by zero. The exception flags must be honored and retained. The driver records the compiler and four deliberate-fault tests. The entry and exit checks detect raised flags under those hypotheses. They do not prove the compiler or libraries conform.

1. The upper endpoint function rejects nonfinite and maximal-magnitude inputs. Its bit step moves a finite number by one representable value toward positive infinity on either sign when the magnitude is at least twice the smallest normal. The smaller-magnitude fallback gives an upper bound also for both zeros and exact subnormals. Negation gives the lower bound. Each strict sign therefore uses the adverse endpoint. This includes the final two products in the determinant test.
2. Write \(L=\sum |l_i|\) and \(r=L+e\). The rounded total used by the radius has at most four additions on a factor path. The amplification \((1+512u)(1-u)^{64}>1\), \(u=2^{-53}\), more than pays for the maximum factor count in the nonnegative expressions. This count includes both copies of the rounded reciprocal in inversion and the rounding of \(1-t\). The extra \(2^{-90}\) is positive. Addition charges the stored coefficients, safe even in cancellation since the summed coefficient errors are at most \(2u\) times their stored magnitudes.
3. For products the exact remainder before coefficient rounding is bounded by \(|c_X|e_Y+|c_Y|e_X+r_Xr_Y\). The two products in a linear coordinate can cancel. Their individual errors and the final addition error total at most \(4u(|c_Xc_Y|+|c_X|L_Y+|c_Y|L_X)\) over all seven coefficients. The code's \(256u\) charge is on an upper majorant of this magnitude before rounding. Inversion requires \(h=|c|>\widehat r\) and \(t=\uparrow(\widehat r/h)\le\mathrm{fl}(.90)<1\). The exact reciprocal identity gives the remainder bound \((e+\widehat r t/(1-t))/h^2\). The center and linear errors cost at most \(u/h+8uL/h^2\le9u/h\), paid by the \(256u h\) term before scaling. Rejected denominators trigger another test or subdivision.
4. For a symmetric matrix with entries \(a,b,c\), the shear \(y\) can be any finite constant. The exact identity \(ac-b^2=(a-y(2b-yc))c-(b-yc)^2\) justifies using the lower product against an upper square after requiring the lower bound of \(c\) positive. A strict pass forces the first factor positive as well. The reported minimum includes every successful call, including intermediate calls in unsuccessful trials. It is a lower bound for those tests and does not estimate a geometric spectral gap.
5. The fitted dual coefficients are arbitrary constants on the box. A poor fit or ill-conditioned central solve may prevent a pass. It cannot bypass the subsequent enclosed matrix decisions. Different dual choices are permitted at the two offset endpoints because it is the original quadratic that is affine in that offset. T192–193 use their separate monotonicity lemma for the smaller slots. The pure polarization replaces the diagonal with the chosen positive coefficient by the difference-of-squares identity. Its validity does not require positivity of the original coefficient.
6. Raw comparisons that remain in the generated code are either subdivision controls, a selection between valid majorants or have independent slack. In particular the unwrapped angular ternaries have at least \(10^{-11}\) slack at the irrational cut and wider slack at the other decimal cuts. The .375 cap is used only with center below .35 and radius at most .02. The .241 caps use lower bounds below .19 or .20 with radii at most .025 or .02. The .29 cap uses a lower bound below .249 and radius at most .02. The .18 skip requires the entire upper endpoint below onset. R202's conditional rank bounds use .2508299 below the true .25083 pressure floor. Taking the floor after adding a positive allowance to the upper dimension gives another bound on the integer physical dimension. Choosing among the padded counts requires no monotonicity in the heuristic used to choose them.
7. The binomial tails and tabulated irrational constants pass independent integer-power tests, including the distinct powers at 1.015 and 1.18, the degree-30 expansion about 1.75, and the two degree-32 seam expansions. At 2 the added absolute errors are included. The V176 interval enlarged by .002199 covers both endpoints. Each external width addition is outward.

## Grid arithmetic and review correction

T203 and T205 use fixed-point Q32. Their source adds checked narrowing after the signed 128-bit products. Flooring by signed right shift and adding \(2^{32}-1\) before the upper shift bound all four products on either sign. The 128-bit intermediates fit even for the extreme 64-bit endpoints. The original reciprocal cast is a separate issue. The scale is \(N=2^{32}\). A lower tick of 1 or 2 makes the upper reciprocal \(\lceil N^2/a\rceil\) exceed signed 64-bit capacity. Testing only \(a\ge1\) misses those two cases, and explicit casts may escape a signed-overflow sanitizer. For \(a\ge3\) the bound fits.

The separate [guarded grid runner](../additional/run.py) replaces all four narrowings in the original files, including both 128-bit reciprocal quotients, with [range checks](../additional/safety.hpp). It checks decimal conversion at the point of use, requires cuts strictly inside each split interval and logs every uncached fractional power. The checked conversion of finite decimals uses the prescribed integer at scale \(10^8\), then integer lower and upper bounds at scale \(N\). Floating square-root proposals are adjusted by exact integer comparisons. The heuristic support slope is reinserted as a fixed dyadic. Grid comparisons use integer endpoints. Piecewise formulas in the radial variable use the seed index and asserted interior midpoint. No seed crosses a radial formula change in its intended domain.

For \(x>0\), a cached power with exponents \((k,n)=(7,10)\) or \((91,50)\) is valid if its integer endpoints \(l,h\) satisfy
\[
 (l/N)^n\le(x/N)^k\le(h/N)^n.
\]
Checking that inequality with unbounded integers removes any reliance on the initial floating prediction and on the exponent shortcut in the proposal routine. The two denominators are distinct and below 100, so the key \(100x+n\) is injective on these pairs. The zero argument returns zero. T205 always selects the short radial branch. It has no fractional-power calls. Requiring a nonempty power list for T205 would reject a valid run, and the companion verifier now accounts for this.

There are six physical slot bands per radial interval. Index 4 returns the partition to zero. Each T203 row contains seven roots. In T205, slot indices 0 through 3 split the support at .9529 for every y interval, giving fourteen roots each. The other two indices have seven roots. The identity for a complete binary forest is \(V=2L-r\) with root count \(r\). A seven-root test for every row was wrong. The revised verifier uses the actual root count in both parity and leaf bounds. I checked the count formulas against the 30 and 78 earlier rows, corresponding to 210 and 910 roots.

**Independent grid reconciliation.** The Docker session ended before the two fully guarded grid reports. I checked the replacement Apple Clang 16 evidence in [results-macos](../additional/results-macos). [grid.py](grid.py) reconstructs the instrumented source hashes from the original files when present, checks the guard and flags, matches all non-time output fields against the earlier records when present, tests forest parity and validates each power bracket by exact rational arithmetic. The [results](grid.out) are as follows.

| Grid | Rows | Visits | Total leaves | Empty leaves | Least positive margin in Q32 ticks | Nonzero power brackets |
|---|---:|---:|---:|---:|---:|---:|
| T203 | 30 | 1,430,194 | 715,202 | 35,115 | 131 | 700 |
| T205 | 78 | 106,680 | 53,795 | 1,729 | 18,479 | 0 |

Both guarded executions succeeded and each rejected all five injected faults. This resolves the reciprocal conversion issue for the two grids used here. Their execution record is separate from the status of the 1,855 affine calls.

## Independent probe

[dyadic.out](dyadic.out) gives the results. All 24 endpoint probes, 36 coordinate constructors, 592 arithmetic pairs, 550 accepted reciprocal checks and 42 reciprocal rejections passed. The 137 matrix probes include singular, nearly singular and scaled shears. For all 78 accepted matrices I checked the reported bounds at every noise-cube vertex with the adverse independent error choices. The arithmetic probes compare against the exact required radius including the actual coefficient-rounding error. All six maximal/nonfinite inputs were rejected and four injected exception cases triggered the monitor. These finite probes supplement the algebra above. They are separate from the full sign traversal and do not verify the geometric reduction of every jet.

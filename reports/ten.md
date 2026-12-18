> Historical prescribed-ten bridge. For the active unified §12 contact proof use [direct-ten.md](direct-ten.md). The R143 pointwise certificate and the specified support/matrix estimates below remain inputs; the B237/S114 value bridge does not.

# Audit ten: effective n=10 at the 9/10 tie and prescribed values through ten

Source reference: `base-edition`, src directory. Read-only source copies fetched for this audit are in `../replays/ten/`. This review uses n for effective dimension and d=n−1 for tangent dimension. Scope is **k=9, n=10, d=9** in the T133 table, plus the value-only inheritance through prescribed dimension ten. It does not independently certify the global regularity/width/contact foundations or the outer arcs audited by other readers.

## Verdict and exact scope

**B237 is a correct implication conditional on the ten-dimensional value theorem.** At a strict positive T133 contact, v>w and strict increase of the all-rank hazard imply I∞(v)<J∞(v). A dimension-free winner of essential dimension n≤10 can be padded by whole Gaussian lines to give an admissible symmetric competitor in prescribed dimension ten with unchanged mass and perimeter. S114's value inequality then gives I∞(v)≥J10(v)≥J∞(v), a contradiction. This is competitor padding; no fixed-dimensional minimizer is assumed stable after padding. No equality classification or assertion that the all-rank winning cylinder fits ten dimensions is needed. The table application excludes exactly its remaining n=10 at k=9; it does not exclude n≥11 there.

**The rank-ten analytic assembly has no substantive gap identified in this reading**, subject to the named shared foundations below. Four short original exact scripts and an additional independent rational audit passed fresh execution. The full R143 exact sign replay also passed fresh execution: 19,608 one-coordinate coefficient tests, angular bisection depth at most 2, no radial subdivision, zero failures, exit 0. A successful replay is only the scalar-certificate part, not by itself the proof of the geometric reduction.

## Minimal dependency chain for S114's values

1. S112 and its earlier outer arcs give I10=J10 for m≥τ89 and in particular equality at τ89. B058's ordinary maximum of (J10−I10)/(1−8(m−1/2)) then leaves only a positive maximum at **m=τ9,10**. Half-pressure initialization, compactness, concavity and the smooth-contact S4 comparison are shared inputs. At a corner S4 is not invoked directly.
2. B062 uses R141 to exclude negative larger-side mean support. R141 is the mixed dilation/normal argument at the same prescribed-ten knot, including the origin-exterior case. Zero mean support is excluded by the admissible centered dilation test and local scaling. Positive mean support invokes ordinary S6 convexification. T132's one-sided exterior comparison at the rank-nine slope then forces effective rank at least ten, hence exactly ten. This needs no spare direction.
3. B063 supplies .33320<b<.340977 and P>.55263. Consequently .978<P/m<.9791. This part needs only the convex ordinary exterior comparison (S10) after B062, plus its elementary hazard derivative; it does not require propagating a pressure differential equation for the entire nonsmooth profile. The b≥b10 sector is immediate from 8g≤b9−b10. The b<b10 sector uses A10′≥1/π first, then A10′>.625 on the resulting narrowed interval.
4. S98t is actually filed as `S098T-PRESCRIBED-TEN-SUPPORT-AND-CURVATURE-GATES.md`. It and B067 give 2.27<u≤r<19.3, C=3−E|A|²<2.133, and the angular price ‖(T−.76N)°‖²≤.0378 E[G+(u−R)²]. R143 supplies the exact-knot comparison on this aperture and forces P=p and the centered ten-ball, contradicting the strict deficit.

The **values** part of S114 does not use its later equality section, S113's equality classification, or the half-mass orientation/equality argument. Those additional claims should not be imported into a value-only paper by a bare citation to the whole S114 theorem.

## Analytic checks specific to this rank

### Opposite mean-support orientation: R140 and R141

R140's integrated radial-drift identity applies with d=9 and b≤.341 to the dilation and doubled tilt used by R141. The latter does not use R140's optional origin-interior/origin-boundary sweep argument. The covariance correction cancels the L″ term with the derivative of the integrating factor. The endpoint and positivity requirements g>0 and r′(0)=g(0) are consistent.

In R141 the dilation parameter is the length increment r, h=2r+r². Direct differentiation gives S′=MU_r and M′=M[bU_r/(1+r)−aE_r u²], with a=h/(1+r). The variance term is retained in the integrated error bound and paid by Cauchy/completion of squares. The small negative U_r allowance is a consequence of centered ordinary stability and the normalized tilt's second moment; it is not a covariance-sign assumption.

The normal leg uses the **actual** gained volume PM∫E(f_y e_y)dy. Each precut factor e_y is nonincreasing; after subtracting θ times that same volume, its worst possible contribution is bounded by max{f_σ−θ∫f_y,0}. Thus the known error of substituting an overcounted tube volume does not occur here. All involved T values lie in the supported smaller-side interval. The last completion of the square yields D_σ−.95(T−S−σM)²≥0. The negative scalar upper bounds therefore contradict it. The regular-nearest-foot/coarea/cut-locus foundations remain the shared T31–32 inputs.

An independent small rational check is saved as `independent-scalar-checks.py`: it checks the B063 final aperture, the three R141 endpoint signs, the shifted small-S bound, and the rank-ten remainder and cone exponents. This is additional to the archived directed crossing script. Fresh independent bounds are g<.000970701147, P>.55263269496, b>.33321136083; the R141 three endpoint upper bounds are −.00054824293, −.00118618597, −.00105088601, and its shifted small-S upper bound is −3.38478·10^−6.

### Support, curvature, and angular price

The S98t short-support contradiction is a weighted-divergence identity in an arbitrary supporting direction. Convexity and symmetry justify |x·e|≤h whenever a support is at most h. Its positive quadratic in (sqrt(y),z) vanishes only at s=z=0, which cannot hold everywhere on the compact full-rank boundary. The series tail uses h²/27<.2, so the factor 1.3 is valid.

The long-support dependency is **Rank R94**, contained in `R093-CHI4-AXIAL-CURVATURE-SUPPORTS-RANKS-5-22.md`, not the similarly numbered adverse-short-support note. Its general scalar obstruction applies at n=10,b0=.3332,L0=19.3. The tested intervals [i/4,(i+1)/4], i=1,…,13, cover [b0,sqrt(11)] completely. The required L0>3sqrt(3) and 11/L0²<.08 hold. The pressure-monotonicity step does not assume b equals its lower bound.

For the curvature cap, the general R115 argument is contained in `R114-115-CHI6-SHARP-SUPPORT-AND-HAZARD-PRICES.md`; R123 is in `RANK-R121-123-CHI8-PROSPECTIVE-APERTURE.md`. The numerical hypothesis used here is the new hazard floor **1.2701**, not a χ6 or χ8 contact hypothesis. The derivation is dimension-general: retain the q*-E q defect in the ordinary exterior Jensen estimate and bound its kernel from below by t²/[2(1+2t/(3r))²]. Clearing that denominator gives the listed polynomial G. For an upward rounded radius, if E q is already at least d/rhat² the desired cap is automatic; otherwise the positive defect and kernel decrease when replacing r by rhat. This explains why the rank-ten use of the integral formula is legitimate independently of the old arc's scope.

B067's matrix proof has the right Loewner direction. Since K−η²<0, its operator estimate requires the **lower** S80 bound T≥b(I+2N)/C, not the upper covariance bound. Congruencing that bound gives bT⁻¹≤CI−2bZ. The affine-in-z endpoint inequality implies the required E(VVᵀ)≤KI. Both endpoints of z∈[.159,2.09] were replayed exactly over the full R,b rectangle, so no commuting-matrix assumption is introduced. R97's projection formula is in `R099-100-SHIFTED-COVARIANCE-PRICES.md`; S80 is in `S091-LOEWNER-SCALAR-REDUCTION-FOR-ANGULAR-TENSOR.md`. Their normalization is consistent with n=10: the projection factor is (n+2)/(2n)=12/20 and the angular residual coefficient is 14/24.

### R143 geometric/certificate interface

The V71 formula uses plus rKH F_u. The replay has minus signs in the corresponding places because F_u is minus the coefficient of its (r−u) term. This is consistent. The four curvature vertices are (0,1/8), (1/36,17/144), (1/12,1/9), (1,1/9), the lower envelope of tangents to K²+(1−K)²/8 at 0,1/18,1/9. Concavity in K on each linear segment and the pressure correction δ=(.341−.3332)²/4 justify testing the eight vertex/endpoint combinations.

The radial fields and tangential divergence integrate to zero in the correct Gaussian/angular measure. E0W=0 holds at this single exact mass. The first three terms of Q contribute exactly P−p. The angular inequality contributes a nonpositive quantity. Thus P E[min Q/L]≤P−p≤0, so a strict nonnegative pointwise certificate forces the spherical zero set.

There are 19 directed radial cells: [2.27,2.6], [R0,2.6] in reverse orientation, [R0,3.5], and the 16 integer-centered cells y=4,…,19 capped at 19.3. They cover the full support range with overlap. The j variable is physically in [0,1]; evaluations at integers 0,…,8 are exact interpolation of a degree-eight polynomial, not tests of physical supports outside the domain. Degree 128 radial transforms are positive for both radial orientations. The script's signed flooring corrections are needed and present. Exactly two radial coefficients at j=0 on each knot cell are replaced by zero; these are structurally zero after the analytic cancellation, not arbitrary negative coefficients discarded by the program.

The true-knot bracket has width 10^−60. The analytic change of variables r=h+κ(r0−h), u=h+κ(u0−h), κ=(R−h)/(R0−h)>1 covers every actual allowed pair by inverse mapping. All parameter derivatives preserve the diagonal double zero. Jet/floor errors are quadratic on the knot cells and uniformly bounded away from them. The claimed 9·10^−7 T* remaining margin is substantially larger than the displayed error bounds. The independent rational script reconstructs the advertised field bounds from the exact integer arrays: (|φ|,|Ψ|,|ψ|)<(1171.50,6.975,4.521), r-derivatives <(2691.74,13.527,11.463), u-derivatives <(31.374,.3320,.1961), and all four radial-field value/derivative bounds <442822. These verify even the relatively tight claimed 2700 derivative cap. The reference version of R143 is the targeted convex-ten note; `R143-CENTERED-HESSIAN-DUAL-RADIUS-SCHUR-BUDGET.md` is unrelated. Its prose's `rank-R143.py` is a stale companion name: the exact concrete script here is `R143-rank-ten-knot-directed-replay.py`.

For the ten-dimensional width initialization, the stated cone two-mode check is internally consistent: d=9, s=−4/3, α=−s(s+d−2)=68/9<8, eigenvalues s−1=−7/3 and s+1=−1/3, second factor r²−(d+2s)=r²−19/3, and inner cutoff exponent d+2s−2=13/3>0. This checks the arithmetic/form substitution, not the general geometric width theorem or singular cutoff foundations.

## Simpler value-only inheritance through dimension nine

The separate low-dimensional papers contain additional equality conclusions and historical alternative proofs. They are unnecessary for this assembly's **values**, once the outer arcs through S112 and the shared ordinary one-contact lemma are available.

For prescribed N=3,…,8 choose a_N=τ(N,N+1); for N=9 choose a_9=τ89. All these anchors are covered by S112's outer region, have a_N≤τ34<.630, and the rank-N ball is an allowed winner on [1/2,a_N]. At the anchor a_N an all-rank winning rank fits N, so I∞≤I_N≤J_N gives I_N(a_N)=j_N(a_N). Maximize (j_N−I_N)/(.64−m) on that interval. B038's strict-deficit half initialization excludes half; the anchor has zero gap. At an interior positive maximum z, S4 gives convexity at b=b_N−z>0, and ordinary S10 gives

    j_N−I_N ≥ (1−m)[A_N(b_N)−A_N(b)] ≥ (1−m)z/π > z(.64−m),

because (.64−m)/(1−m)≤.28<1/π. This contradiction proves the interval; above it S112 gives the values directly. This is R237's one-contact proof with only a suitable single anchor, so the full dimension-free theorem is not needed for this preliminary N≤9 conclusion.

Accordingly:

- N=1: retain the direct half-normal/BV argument.
- N=2: retain the precise external planar theorem; this review does not independently validate that paper.
- N=3,…,9: outer arcs + strict-deficit half initialization + ordinary one-contact bridge suffice. No separate equality proof or whole-profile differential inequality is required.
- N=10: the extra S114/B062/B063/R141/R143 knot chain is essential to the present B237 route.

If citing the independent lower-dimensional papers as cross-checks, label them that way rather than making them necessary premises. No equality classification follows just from the value-only bridge.

## Replay ledger

All original files were read before execution; commands ran from the owned `replays/ten` folder. The CPU-intensive replay used one Python process with BLAS/OpenMP thread counts set to one. Fresh outputs have suffix `.fresh.out`.

| Script | Exact scope | Fresh status |
|---|---|---|
| R143-exact-knot-interval-check.js | τ9,10; true R10 bracket width 10^−60 | PASS, exit 0 |
| R141-directed-knot-and-slope-replay.js | coarser knot, pressures, θ0 lower bound | PASS, exit 0 |
| B067-support-and-Mills-directed-check.js | support gates h=2.27,L=19.3; C<2.133 | PASS, exit 0 |
| B067-angle-endpoint-directed-check.js | angular price .0378 over full R,b rectangle | PASS, exit 0 |
| R143-rank-ten-knot-directed-replay.py | 19 radial cells × 2 pressures × 4 curvature vertices ×129 radial coefficients | PASS, exit 0; 19,608 tests, depth 2, no radial subdivision |
| independent-scalar-checks.py | independently reconstructed aperture, endpoints, moments, remainder, cone arithmetic and coefficient-sum bounds | PASS, exit 0 |

Shared prerequisites still require their other assigned audits: S112 outer arcs; B038 strict-deficit half initialization and zero-pressure width; existence, regularity, cutoffs and S4/S6 convexification; T132; general S10 exterior comparison. T133 itself and the global contact/maximizer reduction are not re-proved here. This report is a scoped independent audit, not claim promotion.

Final replay output: `[0, 2.27, 0.341, 0, 0] 0 [] False 2 0 19608`. Here `False` is the absence of a negative v-test, not a failed proof; the script concludes with `assert verify(row)`, and the process exited 0. All six listed checks are complete. No new substantive proof correction was necessary in this rank; the recommended changes are the exact dependency/certificate names and the value-only simplification above.

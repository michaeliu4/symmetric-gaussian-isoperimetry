# Small-pressure audit, 17 December 2026

## Verdict and scope

**Conditional pass for the short CONTACT-PRESSURE-015 route on every actual positive maximizing contact with 0<b<=.15. No concrete fatal gap was found.** The condition is the global contact construction, compact smooth strictly convex essential-core reduction, scalar knot ordering/bounds, and the underlying integrated Gauss identity identified below. This is not an independent verification of those global foundations or of the full prescribed-dimensional theorem. It does not classify arbitrary stationary cores.

The .15 route covers arbitrarily small positive b directly. It makes the separate .12 splice unnecessary for coverage. I read the .12 chain and checked the interfaces and shared formulas, but did not independently encode every scalar row of S-OPTION-11/R251 or every secant in G299b. Thus the stronger replay statement below belongs to the .15 route; it should not be described as a second complete numerical certification of the .12 proof.

Inputs are the audit's pinned reference base-edition. The corrected G303 text has SHA-256 4f5389bdecd94c13b4f01f7cf228caff45d428678da8dafec8a80b80823512f2 and contains the Hilbert–Schmidt commutator repair against z_c/2. CONTACT-PRESSURE-012-ASSEMBLY.md has SHA-256 0c27af43fe85ef43ff5b4435ac4dc8d4fa927b0200d05e426e8213356f64a4aa; CONTACT-PRESSURE-015-ASSEMBLY.md has 98b290386cf5c685f1f8738d79992369cfd9c1fc9e4c873057cf0af252de3240.

## Exact ranges and joins

The integer k labels the cylinder knot k/(k+1), not a core dimension. The core has tangent dimension d and effective dimension n=d+1. At an actual strict T133/T240 contact, the global rank reduction gives n>=k+1. R139 gives b>1/sqrt(k), and S98s §1 gives b sqrt(k)<=1+.413/k. Thus:

* 0<b<=.15: all integers k>=45 consistent with the strict pressure inequality, and all effective n>=k+1 (in particular n>=46), with no upper n cutoff.
* 0<b<=.12: all integers k>=70 consistent with that inequality, and all n>=k+1 (n>=71).

There is no finite list of small-pressure ranks. As b tends to zero the possible k diverge; no estimate in the terminal proof is passed to a limit or asserted by continuity from a mesh.

Use T250 §1 as the setting, with its numerical .065 aperture replaced only in the specifically rederived preliminary estimates. It supplies a<x_*<b, 1/2<=y=a/b<1, ordinary even volume stability, and D,T>0. Roundness is excluded by the exact exterior identity and strict increase of its model function. Consequently epsilon=b^2 D is positive, and the relative variables t=T/D, lambda=Lambda/epsilon, gamma=Gamma/epsilon are defined for every b>0, regardless of how small b or D are. No statement at b=0 is needed.

The dependency order for the chosen route is:

1. T134 lower Schur estimate and exterior price -> S-OPTION-12's initial Z<=2.5M. Only then invert M-bZ, which is positive for b<=.15. The inverse is not borrowed from a half-mass minimizer. S-OPTION-12 gives D+.56L<=1, T<.785, t<1.18, lambda<=1.29t, M>.480bI and the moment estimates.
2. T257 uses those broad estimates. S-OPTION-13 then gives D<.310, t<.651, gamma<.692, lambda<.416, c/epsilon<1.96, Y<1.885, and 1-y>.525 gamma D. It does not need y>.75 to obtain these bounds.
3. T256a gives y>.75 at that broad entry. Under a hypothetical y<=.75 it improves D to <.195377, then obtains H/b<.219253, contradicting x_*/b>.9798. This step is needed before R253/R254. It cannot be replaced by T256, whose hypotheses are the tighter final entry.
4. R253 and R254 use the least dilation z in [0,1] for five simultaneous upper bounds on the same core. All faces improve at that same z, so the minimum is z=0. This yields D<.16, t<.583, gamma<.555, lambda<.279, c/epsilon<1. The argument is a continuity/minimum argument for a fixed five-number vector; it does not assume a family of bodies or an unproved full theorem.
5. T256 gives y>.9798-.16*.865=.8414>.841. Its hypotheses are met since .583<.60 and .279<.28.
6. The corrected G303 requires y>=.84, D<=.16, c/epsilon<=1, gamma<=.555, lambda<=.279 and R253's z=0 angular moments. The last are retained from the same calculation, including J(Psi)/epsilon<=1.786, J(theta)/epsilon<=.95, j<=.65 and |Etheta-a|<=.68bD. The final quartic/dual comparison is contradictory on the entire enclosing rectangle.

For the optional .12 route the joins also agree: S-OPTION-11 -> R251 gives (.119,.560,.536,.269,1.28) for (D,t,gamma,lambda,c/epsilon); R252 improves only the last coordinate to <.95; T255 gives y>.885; G299b needs only (.12,.54,.27,1) and y>=.88. No narrow V95/V96 numerical aperture is needed in these joins: R250-pressure rederives the .12 input.

## Analytic checks and boundaries

* **Ordinary stability, no hidden dimension cap.** T223's opening originally assumes an odd spectral condition. T244 §1 proves the unshifted form actually used here from ordinary even stability: apply it to g nu when E(g nu)=0, and subtract the position projection for general odd g. This is essential. Import only that form and T223's shell algebra, not T223's old n<=48 sufficient hypothesis. T246's even/odd sum is then valid in every effective dimension in the above ranges.
* **Noncommuting matrices.** The weighted eigenbasis traces in R251/R254/G302 use (Sigma J_0)_{ii}>=0 from inverse order and Sigma^{-1}=I-bU+U^2+J_0. They do not require Sigma and J_0 to commute. I checked the direction of the mixed-trace debit, the shifted cubic in R254, and the change of centering in G303. The corrected G303 pays the first commutator by less than .11 z_c, within the retained z_c/2; the operator-norm-only predecessor must not be substituted.
* **Small b.** In factors such as c/b, the input c<=b^2 k_z D must be retained before replacing b by .15. R254 explicitly does this in the normal-predictor and anticommutator estimates. The negative b^2 lambda cost is paired with its positive b-dependent term before endpoint substitution. G303 similarly keeps g^2 b^2 until combining it with -.545 b^2 lambda. A naive independent endpoint substitution in these negative terms would be invalid, but it is not the stated derivation.
* **Exterior model.** T249's Jensen majorant and its concavity for q<=3 follow from the displayed integrated derivative inequalities; the large-q tail is separate. T256 improves the sign of the angular remainder where theta>=a; it does not apply the small-q concavity on the tail. T131 §B supplies the needed strict concavity of the exterior model, independently of its separate unfinished signed-tube application.
* **Joint angular/Gauss price.** G170 §1 preserves R, Z and the cubic moment when transporting the principal-fraction measure to two endpoints. Its positive quadratic cost cannot increase after conditional averaging. T253's determinant and four signs were reconstructed exactly in the new replay below. The integrated Gauss commutator identity remains the shared angular foundation: S98w-CLIPPED-GAUSS-COMMUTATOR.md supplies its general integration-by-parts formula, with the untruncated choice phi(t)=t, D(t)=t^2 recovering G170's P. The parent reports that the angular auditor independently verified this recovery. I read that formula but did not independently rederive the full covariant commutator from scratch.
* **Scalar rank foundation.** R139 and S98s §1 use only scalar chi formulas. The RANK-SCALAR-AND-ENVELOPE-MANUSCRIPT contains both scalar arguments and an unrelated full-profile claim via Viana/Chen. Only its scalar section is an input here; its §1 full-profile argument must not be imported. The source-based Berg–Pedersen representation and global knot ordering remain with the global auditor. I independently checked R139's first degree-12 Bernstein identity, not its entire source theorem.

## Replays and outcomes

All files below are in ../replays/low/. Scripts were read before use.

* `G303-replay.py`: copied supplied exact-rational script, inspected against the displayed definitions, PASS. It reproduces both cube comparisons, the seven weak-quartic Bernstein bounds, and all 16 endpoint polynomials. The smallest first-row constant is 1.866890454...; its remaining bounds are -6.649742, 14.834424 and tail debit 9.014613. All four coefficient summaries clear the stated strict bounds. This checks terminal algebra, not all preceding geometry.
* `independent_checks.py`: newly transcribed SymPy/rational checks, PASS. Reconstructs T253's determinant directly from its cleared matrix, proves P0–P3 positive for every r>=0, checks R254's size, translated-cubic and operator endpoints, shell square-root majorants and gamma/lambda/t faces, R139's first degree-12 polynomial, the global .62 Gauss scalar price, and exact k thresholds. The current log also records the R253 c-face checks.
* `exact_feedback_checks.py` with `rational_interval.py` and `feedback_checks.py`: newly transcribed S-OPTION-13 feedback, PASS. Rational intervals use exact Fraction arithmetic and integer-root brackets with denominator 10^40; no floating-point sign decides an assertion. All five rows pass operator, reciprocal loss, displacement, gamma/lambda/t, Y, c and D bounds. The smallest final D clearance is >.00023296. It also certifies the two exterior joins and T257's three Young/quadratic maxima. The .125 constant has maximum debit <.12494336, so its narrow margin survives an exact outward root calculation.
* `feedback_checks.log`: also includes optional 70-digit diagnostics of T134's Gaussian integrals and omega>.58694427, and T256's derivative lower bound >.13794940. These numerical quadrature/erfc evaluations are not promoted to interval proofs; T134 provides a separate finite Taylor argument for its brackets.

The only initially missing substantive file was `T256a.md`. It was fetched at the pinned commit and saved here with `T256a-provenance.txt`; Git blob SHA 3805267fef8dba672a221b6b3fe920d5e67c2437. Guessed standalone `V93.md`, `V093.md`, `V95.md`, `V095.md`, and `R6.md` paths returned 404; these guesses are not proof evidence of missing mathematics. Use S98w for the recovered Gauss identity and the scalar manuscript/Appendix A identified by the global auditor. No remaining filename blocks the local .15 chain.

## Remaining qualification

The new replay does not encode every derivational inequality in the long analytic chain. The analytic continuation below checks the remaining primary implications by direct derivation, with exact scalar certificates added where needed. The external special-function input, global existence/contact/regularity construction, and Gauss commutator foundation must be reconciled with the other audit reports before making an end-to-end theorem verdict. No acceptance, publication or equality-classification claim is made here.

## Completed analytic continuation

The parent requested completion of the local analytic chain after the first report. This continuation leaves precisely three shared imports: the actual contact/regularity construction, the scalar rank bounds, and the integrated Gauss commutator. **Within those imports the .15 exclusion passes the analytic audit, including its full positive-pressure interval.** No new missing file or substantive correction to the proof was found. The following records the specific derivations checked, rather than treating numerical output as their justification.

### 1. T250 §1: ordinary identities and initial bounds

The matrix estimate `(3-Q)F >= b(I+2N)` follows from the centered even coordinate-normal test. Its Gram matrix is `(3-Q)F^2-b(FN+NF)-bF`. For example, the positive Sylvester inverse applied after conjugation by `F^{-1}` gives the asserted order without commuting F and N. The trace inequality is `(d+3)ab<=3-Q`. Cauchy gives `d a^2 Q >= (1-ab)^2`; eliminating d yields

`y >= (1-B)^2 / [Q(3-3B-Q)] >= 1/2`,

because the denominator increases for `0<Q<=1-B` and has endpoint value `2(1-B)^2`. This does not use a half-value theorem. The odd drift form follows by applying ordinary stability to the components of `g nu` after removing the position projection. Its normal test gives `Rcal=Z-N+bNF^{-1}N>=0` and hence the shell form of T223 in all effective dimensions here. Positivity of F and N follows from the compact positive core; the support and Simons equations give `Lambda>=2 Var(p)` and `s>0`. The latter ensures all angular gauges are smooth.

The identity `Sigma^{-1}=I-bU+U^2+J0` gives `Sigma <= (1-b^2/4)^{-1}I` by completing the square. The spectral floor follows from `(3-Q+b^2)U>=b(I+3U^2)` and a scalar quadratic, with no rank estimate. All later uses of weighted spectral Cauchy come from `I(1)=(1+D)/a^2`, `I(t)=1/a`, `I(t^2)=1-c`. Positivity of `(Sigma J0)ii` follows from inverse order, not positivity of a nonsymmetric product as a matrix.

### 2. T134 and S-OPTION-12: initialization without a circular inverse

The averaged log-Jacobian defect is exactly `(Lambda+t W(t))/(1+at)^2`. Jensen and the strictly concave exterior model yield the common exterior budget. Only the lower Schur estimate is used first. The rough Q bound gives `M>.42bI`; if the largest generalized eigenvalue of Z/M were at least 2.5, the single corresponding summand in W(1.13) would exceed the exterior budget. The comparison is strongest at y=1/2 because its difference increases in y. Thus `M-bZ>0` is established before invoking the inverse-normal formula. T124–125's last inversion paragraph requires only ordinary stability and this positivity, not its earlier half-winner hypotheses.

The same spectral summands give `lambda<=l t` and `L<=K(1-y)`. Combining the trace bound

`D <= 2y-1+b^2 y(1-2y+L)`

with this last inequality gives `D+alpha L<=1`. For the radial/angular input, the support-centered Simons identity gives `K_*<=t`, `J(s)/epsilon <= (t-K_*)/(1-B)` and

`Cov(q,s)/epsilon <= lambda + sqrt(lambda(t-K_*)/(1-B))`.

The ground-state estimate uses `s^3 <= 1.25m s^2+(s-m)^2(s+m)` and `q|grad x|^2<=4K/3`. The latter follows from the scalar maximum of `9(x^(4/3)-x^2)` on [0,1]. The projection decomposition in T248 is an exact expansion of `tr A(A-aPi)^2`; its first term uses the shared integrated Gauss price and its second uses the support form. It yields S12's bound for t. Multiplying before applying Cauchy, with `D+alpha L<=1`, yields the additive bound for T; no independent budgets have been added.

The mean identity `r E s^3=E(q theta)-E((q-m^2)(theta-rs))`, followed by `E s^3>=m^3`, gives the quoted r estimates. The refined bounds retain `t-K_*<=.295`. Finally the top-Z-vector estimate uses `m'=E A(e,e)<=sqrt(E|Ae|^2)` and the monotonicity of `(z^2-am')^2/m'` on `m'<=z` for z>a. This justifies the .595, .452, 1.83 and .480 ceilings. All three S12 feedback rows and these refinements now have exact outward-root replay in `entry_exact.py`.

### 3. T257: the signed pressure product

The sign split is exhaustive. For `P(s-m)<=0` the cross coefficient is either nonpositive, or bounded by the AM–GM cost of the two positive square terms. In the tail `s>=2`, `-P<=1-bs/2`; the expression in `-P` decreases to that endpoint. Substitution gives the displayed quartic in `s-3`. For `s-3>=-1`, its cubic is bounded below by `-.55755(s-3)^2`; the remaining quadratic has negative discriminant and positive leading coefficient.

For the opposite sign and `m(s+m)<=2`, completion of the square after setting `(s-m)/P=m+t` gives the stated debit with `H>=-xi`. If `m(s+m)>2`, only `0<s-m<mP` can cost anything. The support upper bound `p<=sqrt(1+D-B)s+B` implies

`(s-1)(mP-s+m)/P <= (1-1/sqrt(1+D))s+B`.

This supplies .293 and .184 at D<=1 and D<=.5. The lower polynomial for H uses `r,x>=1/sqrt(d)` and the lower bound on m. The resulting debit is a convex function of b on [0,.15]; its endpoint tests pass exactly. The final Young bound is affine in the variance fraction and convex in b at the indicated endpoints. The quadratic maximum in the remaining angular coordinate was checked exactly in the first-pass replay. Thus the .127/.125 constants apply all the way down to b>0; they are not numerical extrapolations.

### 4. S-OPTION-13: reciprocal fit and pressure centering

For `W=F^{-1/2}NF^{-1/2}`, the three moment identities in §1 follow by tracing powers of W. Linearizing the inverse at `F Sigma^{-1} F` gives

`e' <= a^2 tr(Sigma F^{-1}C0 F^{-1}Sigma) <= c/[g^2(1-c)]`.

For the second inequality set `H0=I-bU+U^2`: `Sigma<=H0^{-1}<=Sigma/(1-c)`, and H0 commutes with U. The scalar chord for W is `W<=w+gb-wgb W^{-1}` on `[gb,w]`. Tracing it against the nonnegative commuting spectral weight gives the reciprocal loss u. This makes the constant-G Schur trial yield `t>=[1-u-zeta(1-lambda/gamma)]gamma`.

In the damped trial the combined coefficient is `(1.13-b) Ncal/(b gamma D)+1.13b gamma D/.489`. Replacing b by .15 is legitimate precisely under the condition stated after S13 (4); all rows using that option satisfy it. It would not be legitimate to endpoint-bound its two signed pieces independently.

The centering identities were checked directly. In particular

`(1-B)(Etheta-a)=bT-2aLambda-J(P,theta)`.

Here `bT-2aLambda>=0` follows because `2 y b^2 lambda <= .05805 t`, not because lambda itself is small compared with t. Expanding `C=E(Psi)` about `aI/(1+D)` leaves the exact pressure-free remainder `D/(1+D)+(a^2-B)[D/(1+D)]^2`. The second term is nonpositive. Also

`tr(Psi-pC)=theta-pEtheta+bP`.

These identities give S13's Z0, Z1 and variance inequality. The joint Gauss estimate gives the unrelaxed numerator `1.611 K_*+t-B lambda+bE(theta^2(theta-a))/epsilon+B Y`; keeping its angular part gives the later R253 improvement. The fit-error identity is exact for noncommuting matrices. Its two alternative debits follow from `C0<=N<=wF`, `C0<=I-N`, or from the operator bound on `b(F^{-1}+b(I-N)^{-1})`. The denominator is positive at each row.

The anticommutator/Sylvester estimates referenced through the older R249 note can be derived directly here: solve `S[S,U]+[S,U]S=[S C0 S,U]` for `S=Sigma^{-1/2}` and center each positive factor in the commutator. This gives

`||F Sigma^{-1}-U|| <= ||Sigma|| ||Sigma^{-1}|| ||U|| c/4`.

Thus the missing local `R249-shell-entry.md` alias is not a missing analytic assumption. The gamma/lambda maxima are elementary differentiations of `2z(1-z)/(A+(H-A)z)^2`; the t bound follows by the tangent inequality for sqrt(z) at 1/2, then `sqrt(1+x)<=1+x/2`. All five feedback rows were already certified exactly.

### 5. R253 and R254: no active face

R253's signed identity was expanded independently:

`E[Pq(theta-a)] = m^2 E[P(theta-pEtheta)] + E[P(s-m)H1] - m^2 r E[P(s-mp)]`.

T257 supplies the sign-sensitive second term; the same centered radial form supplies the third. The mixing fraction beta lies in [0,1], so its two estimates may be combined. The Young charge `(lambda-2v0)/2` cancels the unweighted v0 term, leaving `lambda Z0/2`; it is not a second expense against stability. The two remaining square-root terms cost less than .0013 after retaining the negative angular remainder. In the scalar trace term, replace b by .15 only while its coefficient is the nonnegative `1-beta`, before writing the negative beta contribution separately. This validates the sign in (253.4).

The lower fit-error face gives `Y>=1.264+.751z+.636(D-.16)`, whereas the upper bound is strictly below `1.261+.35z+.636(D-.16)`. The .003+.401z gap is uniform. These enclosing inequalities are now checked as rational polynomials over the whole rectangles in `independent_checks.py`.

R254's translated-cubic expansion was checked from the three I-moments, including its negative pressure term. Its high-eigenvalue estimate does not assume the K ceiling it is proving: insert `K0<=(1+rho^2)/(1-c)` into the top summand and use monotonicity of the cubic divided by `1+rho^2`, then obtain K. The G norm is bounded by a convex scalar function of the spectral coordinate; its second derivative stays positive for `a/u<=1/g`. The endpoint envelopes are convex increasing functions of z and are below the stated affine ceilings.

The mixed traces in the normal error and shell variance share the slack `r-delta`; the two are not charged separately. G297's weighted square is valid pointwise because `p>0` and `A/p<=I/a`. Its expansion uses the exact reciprocal identity `p^{-1}=1-P+P^2/p`. T223's harmonic shell bound gives the lower lambda cutoff; its first term gives `X^2<=(1+b^2/8)(gamma-lambda)`. The remaining gamma, lambda and t faces follow from the displayed E polynomials, checked exactly. At z=1 all five bounds hold strictly by S13, so the minimum-z argument has an actual starting point. No positive minimum can have all five inequalities strict. The output at z=0 is itself strict.

### 6. Exterior support: T249, T256a and T256

The analytic exterior estimates and their signs were checked through their integral formulas. Jensen on the principal-fraction weights gives the majorant F(q,theta). Its concavity in theta is proved only for q<=3 using the integration-by-parts inequality in T249; the tail uses a separate single-sign-change comparison. In the improved middle region theta>=a and L(q)<=L(t^2), so the angular cross term is nonpositive. The two cutoff values 1.078 and 1.10 satisfy respectively `1.078^2>1.16` and `1.10^2>1.196`, as required.

The exact derivative density of the exterior model is `r(r+b)/(1+vr)^2` on `0<r<z`. Expanding the exponential from below before integrating gives `1/6-sqrt(pi)b/12-5b^2/6`; the nonzero exponential tangent supplies the stronger .1375 bound. The N lower estimate follows from the same integral with one logarithm, where the two linear-a terms cancel. The second-derivative lower bound follows by dropping the positive score square. The j bootstrap functions have strictly decreasing ratio to j, so the single upper-end tests imply the stated bounds without assuming an initial j cutoff.

New `exterior_exact.py` certifies the T134 Gaussian brackets by rational exponential/alternating-integral remainders, encloses pi using Machin's identity and alternating arctangent sums, and certifies both T256/T256a angular entries, the derivative floor, second-derivative bound and N floor. All pass. This supersedes the first report's need to leave these particular Gaussian evaluations as only high-precision diagnostics.

### 7. G303: tilted fit and final projection

The corrected mixed formula follows from G302 by replacing `L(Ynu^T-pF)` with `L(Ynu^T-F)`; the added `Q(P,Psi-C)=Cov(q,Psi)-2E(P Psi)` cancels the old pressure covariance. The weak Gram estimate retains `t ell(t)^2=gb(a-t)_+^2`, yielding the factor 1.023 without counting axes. The fluctuation identity is `J(Psi-C)=J(Psi)+Lambda|C|^2+2 C:J(P,Psi)`. Combining the optimal tangential fit and its orthogonal normal column gives the paired inequality with coefficient 1.82; it uses the same variance, not two applications that spend it twice.

The scalar tilt loss follows from `1-sqrt(gb/t)<=(t-gb)/(2gb)`. The first trace error is controlled in Hilbert–Schmidt norm by less than .11 z_c and is paid from the retained z_c/2. The other normal and nuclear-norm products have the stated b factors before replacing b by .15. The potential-weighted dual bound applies ordinary stability to both centered factors. Its error coefficient is at most `2sqrt(v/D)<.113`, and the positive difference from its truncated potential is bounded by 2|P|; thus its W_d denominator stays above 1.8175.

For completeness the preliminary `lambda>.13` step was independently bounded: the coarse right side of (303.2) is at most a rational constant plus `-.4458r+.02377sqrt(r)-.4458alpha`, whose maximum is below .046. The T223 contradiction at lambda=.13 is positive at gamma=.462978 and increases thereafter. The extra scalar checks now appear in `independent_checks.py`.

The projected fourth-degree test uses the full ambient normal component before the tangential projection, and its `-8 E w^2` term pays the remaining pressure product by completion of the square. The weak-direction recurrence gives `V_i<2.018` and `A_i<10.14` with Gram bound 1.004; these constants were independently checked exactly. In the polynomial lower bound, the coefficient of the unknown normal covariance is negative, so the upper estimate on e'_i has the correct direction. The favorable high-axis correction is supported on `t>=a`: its affine line remains nonpositive there, and weighted Cauchy returns more than 12D. The terminal polynomial is separately convex on the enclosing rectangle even though its endpoints need not be realizable. Hence the 16 exact endpoint signs suffice for all admissible parameters.

### Final local status

No unfinished primary analytic implication remains in the chosen .15 local route relative to the three stated shared imports. This is a mathematical audit with exact scalar replays, not a formal proof checker. The .12 route remains an optional alternative with the first-pass qualification unchanged. There are no additional missing filenames requiring retrieval for the .15 conclusion.

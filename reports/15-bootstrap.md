# k=15 bootstrap gap hunt

Date: 2026-12-17. Frozen source: `base-edition`. Evidence is in `replays/midlow/bootstrap15/`. This pass owns no source manuscript or accepted claim.

## Verdict and division of work

**No blocking analytic gap found in the assigned bootstrap interfaces after two explicit repairs below.** T215–218 exact replays pass. Independent exact checks close the V217 Cayley/normal/width returns, V218/V221 norm and sector constants, V221's eight inverse rows, V221/V224 heavy-column comparisons, the centering transfers, and V220/V223 transport calculations. The matrix identities were checked without assuming commutation of the actual covariance matrices.

This is a conditional closure of these interfaces, not a new verification of every ancestor of the whole Gaussian theorem. T212–214 and the T213 shifted Schur identities are independently closed by `reports/spectral.md`; this audit uses that result and does not duplicate those replays. R296–303 and R215 belong to the other assigned auditors. R195's cancellation and cost specialization were independently verified by mid13 in `replays/mid13/reflection15.py` and `.log`; the actual moving-tilt geometric costs feeding it are checked here. The tie15 owner retains its exceptional-sector replays, central/tail certificates, support-union checks and high-band cubic/transport certificates.

All applications remain at an actual positive maximizing T133 contact with a smooth compact convex essential core. Spare-line tests require a genuine dimension-free winner. None of these conclusions applies to an arbitrary stationary body or to a fixed-dimensional minimizer merely embedded in a larger space.

## Two repairs to make explicit

### 1. V223's P is nonnegative on physical states, not on its entire rectangle

V223 section 1 says that P is positive on `0<=r<1.04, 0<=e<1.115`. This is false: at `(r,e)=(1.03,0)`, `P=1.915(1-.97*1.03²)<0`.

The proof can be repaired without changing any constant or final comparison. Its actual inequalities give

`0 <= k/T <= 1-.97r²+.0585er-.0238e²`,

and therefore `P>=0` on physical states. The same conclusion follows from the nonnegative angular square-root budget. P is increasing in e. Starting from a physical state, it stays nonnegative as e is increased to 1.115. A remains positive, and along this segment

`H_e = 6.4 A A_e - .1941(2eP+e²P_e) <= 0`.

C is increasing in e; at e=1.115 both P and H are positive throughout the r interval. Consequently the intended upper bound by `PC/H` at e=1.115 is valid on the feasible moment region. The final cubic was independently reconstructed, with positive lower bound `.00045884020924989824` after the stated shift by .32. Use the feasible-state qualification instead of claiming positivity on the full rectangle. This is a proof-writing repair, not a counterexample contact.

### 2. T217/T218 actual-tilt costs need not rely on unlisted .66/.69 bounds

The displayed certificates do not separately list the bounds `(1-t_i)k_i<=.66` and `<=.69` used in the C2/Ct estimates. Those bounds may follow from the actual chosen tilt, but the following explicit replacement removes that dependency:

* The displayed `k_i<=1.36` and `t_i>=g>.479` imply `(1-t_i)k_i<.71` (for t_i>=1 the expression is nonpositive).
* Since `C_ii=M_ii+E(theta nu_i²)`, `M_ii<.443`, and `N_ii<.44`, Cauchy gives `C_ii<.443+sqrt(.29*.44)<.81` for T217 and `<.443+sqrt(.185*.44)<.73` for T218.
* Replace `.66*1.14` by `.71*.81`, `.69*1.089` by `.71*.73`, and the corresponding trace corrections `.66/n,.69/n` by `.71/n`.

The exact resulting upper bounds are

| Quantity | T217 | T218 | Retained permissible constants |
|---|---:|---:|---|
| C2 | 3.90037218947 | 3.64392397898 | 4.05, 3.78 |
| Ct | .36508784615 | .35572463492 | .42, .36 |

Thus the R195 specialization and all final polynomials are unchanged. The Co bounds do not use the missing .66/.69 assertion and retain the displayed estimates. The source's C-basis is essential: its off-diagonal identity is not valid after silently replacing that basis by an eigenbasis of M.

## Spectral and dimension interfaces

The actual tangent dimension is d=n-1. T212 gives `lambda_(d+2)>1.772-.00575d`, from ordinary even stability with no support or spare-line premise. It dominates T211 on all relevant d>=15, because the difference of the two stated floors is `.00145d-.018>0`. Therefore the three conservative floors in the existing consumers are valid without using T211's support hypothesis:

| Effective n | Actual d | T212 lower floor on band | Consumer floor |
|---|---|---:|---:|
| 16–20 | 15–19 | 1.66275 | 1.653 |
| 21–25 | 20–24 | 1.634 | 1.634 |
| 26–29 | 25–28 | 1.611 | 1.611 |

T213's shifted Schur complement uses the n-dimensional negative position plane for `L-1-sigma`, and its orthogonal complement is positive by the `(n+1)`st odd eigenvalue. Both noncommuting identities and the position-orthogonal loss are covered by the independent spectral audit. No physical mode count is padded. In V217 one may also use this stronger ordinary gap directly instead of its weaker R295 return; its earlier width argument remains useful for the reciprocal support floor p>.298.

## Operator bootstraps

### T215–218

T215's map `Jv=Pi P^-1/2 v` is an isometry since `E Pi=P=I-N`. Its compressed curvature is `C=P^-1/2 M P^-1/2`, and the second-moment defect is `P^-1/2 U P^-1/2`. The resolvent compression identity in T215.1 is exact. After taking trace against P, its error is bounded by `||(I+MP^-1)^-1||² tr(U)`; the transpose-equivalent orientation gives the same norm. Thus an accretive floor on the actual nonsymmetric tangent regression is sufficient; simultaneous diagonalization is unnecessary. The scalar Hermite slack has positive denominator and is integrated against the same physical tangent law.

The T215 physical metric floor follows by writing `M=m0(I-XN)+D1` and completing `(I+V0/2)D1(I+V0/2)`, with `V0=P^-1-I`. This gives the stated `-.085 V0²` term. Concavity of the remaining scalar polynomial makes its two spectral endpoints sufficient.

For T216, choose the actual eigenbasis of `C=E(A+theta nu nu^T)`. In that basis the centered column variance splits into the orthogonal tangent and normal components, and `E|(theta-bt_i)nu nu_i|² >= ||H_i||²/||N||`. The identity

`F e_i = b(t_i p_i+n_i)e_i + b(1-t_i)N_i^perp - H_i^perp`

keeps the needed off-diagonal term. Completing H_i^perp uses the unused part of the same normal variance once. All six scalar controls for that completion pass. The slot tilt k_i depends only on fixed global moments; it is not a differentiated spatial field. The Hermite remainder and the tilt cost are taken on the same weak slot. T217/T218's conditional positive-part tests clear positive denominators; on k1<=0 the actual tilt is zero and the slot inequality is automatic.

T218's shell payment is an independent simultaneous upper bound on W(1), combined convexly with the exterior clock. It is not added as a second credit. The sign `a/6-1.10a²<0` follows from its a>.1637 premise. Its moving roof retains the actual d and m=da². The certificate's expression `1.274-.40(y-.79)` is exactly `1.590-.40y`.

### V217–218

V217 first obtains S<3.52 and D<.20 by the dimension-aware Cayley inequality, before using angular or sharpened normal inputs. Independent rational substitution reproduces both Cayley feedback rows. The identity `n-r*-S=(1/a-1/c)(1/a+1/c-b)` has the correct factors. The R280 paired loss .328 remains valid at a<=.2581: on t>=1/3 its second factor is <=2; below that use `2+.2581(4/3)`.

The curvature bootstrap alternates the same exterior W bound with the operator moments and the valid pressure inverse comparison. Generalized eigenvectors give `N<=cF` from `Z<=cM0` and the normal residual inequality. It does not presume commutation. V217's heavy-normal comparison uses the R276 perspective with its new pressure and secant constants; the needed derivative sign is satisfied. At a=.2445 its lower T bound is `.158312115868`, above the relevant upper `.152209648784`; the difference increases on the final a interval. The width ODE uses N relative to F and the actual position law, and its modified coefficient is b/.84. The final endpoints reproduce N<=.62F and Z<=.66M0.

V194's coordinate drift moment proof was checked with b<=.262, not its old b<=.254 aperture. Exact bounds are `Ey^4<=3.06994302365`, `Ey^8<=108.083032244`, `Ey^16<=2098964.60363`; its reciprocal-gradient coefficient is below 6.004. The directional normal fourth moment is the mu=0 instance of S98zk.3, which uses only the normal ground identity and ordinary even stability, not the small-pressure spectral theorem stated elsewhere in S98zk.

V218's shifted norm and sector constants were reconstructed from the V206 formulas; its two final inverse quartics have already been independently checked by tie15. No old n=24/25 numerical aperture from V202 is imported.

### V220–224

Use `V220-REVISED.md` (also the current corrected V220 text), with the exact identity

`a²(n-r*) = D + (c-a)(1+a/c-ab)/c`.

The old extra a/c factor is invalid. The separately saved V220 erratum supplies an alternative weaker historical transfer; it should not be confused with the current revised constants. The revised displacement slopes .660 and .586 imply the consumers' a>.2049 and a>.2056. V223's analogous .480 slope implies all four displayed lower a endpoints.

The V202 inverse framework used by V218/V221 was independently derived. With `Sigma=D+tQ`,

`K=K0+(I-N-tDelta)P`,

where `P=D^-1 Q^1/2 (I+tQ^1/2 D^-1 Q^1/2)^-1 Q^1/2 D^-1` is positive. **Both inverse factors are necessary.** The loss relative to K0 is obtained by completing in sqrt(P_ee), using `||Pe||²<=||P||P_ee`. The quadratic variance of N is retained in `M0D^-1`; it pays the loss before the inverse-square chord is used. The resulting real-part quartics therefore require no commutation of M,N or Delta.

For V221 I checked all eight pressure-complement choices m,c,t, derived all five quartic coefficients before rounding, and bounded the global minimum by strong convexity. The smallest floor is `.410654139752 > 1/2.44`. The **separate** projected bound has square `2.58664996604 < 1.62²`; the ordinary centered bound has square `2.65560588720 < 1.64²`. The latter must not be substituted for the former in the exceptional-sector inputs. Sector radii remain below .408 (V218) and .544 (V221).

All two V221 and six V224 heavy-column comparisons were independently checked, including their pressure-dependent upper T bounds. The tightest V224 gap is `.05157958818` on [.210,.2125]. R276's secant and perspective hypotheses fit the stated new ranges; its old numerical pressure restriction is not used as a theorem without checking these substitutions.

V224's exact identity `Sigma^-1=I-abT+a²T²+J` follows by conjugating both covariance identities. Its step `T-uI>=1.74J` is valid because the bracket multiplying T-uI is a function of T, bounded above by .962; it does not require J to commute with T. Its numerical-range expansion is exact after the u z terms cancel. The subsequent center, inverse and sector quadratics were independently reconstructed by tie15 and are not duplicated here.

## Centering and the actual common fields

S98zzzc section 3 uses the ordinary even tests `p(f-Epf)` before scalar completion. Polarization gives the two-mean charge; discarding `(Ep²+ab/2)-1>=0` is legitimate for the whole positive semidefinite mean matrix. The radial taper credit is used exactly once. The odd pY trace bounds its radial mean; no second projection correction is inserted into the moving-frame comparison.

S98zzzp/r depend on the numerical beta ceiling only through the normalized coefficient beta/B² in their final charge. Hence S98zzzs's beta=.19 is allowed because `.19/1.085²<.17`. Its other D*,B,p and pressure-complement hypotheses fit S98zzzr. The global taper and centering remain unchanged through the spatial joins checked by tie15.

For S98zzzt section 5, only the zero-cross case is needed. Its biased mean supporting inequality was independently reproduced by the three discriminant polynomials, four support-curve controls and positive Taylor tail. The v<=.75 restriction and the fourth-moment argument of sections 3–4 are not needed for this consumer. `Lambda<.0845D*` gives k>1.90; `k<=2/(1-b²/8)<2.018` follows from the radial identity and Cauchy. The largest normalized charge is `.0643410413306<.06435`; the other branch is below `.054854869<.056`. For beta=.21, B in [1.16,1.345] gives beta/B² in [.08,.16]. The four U.2 charge maxima are

`.037000614749, .040501653964, .044184621840, .047969753295`,

all strictly below .048. The exact rank identity supplies the decreasing high-B branch. This proves the combined centering allowance, with one radial credit and no odd-projection reuse.

## Replays and evidence

| Script/check | Observed result |
|---|---|
| T215-portable.py | PASS: four clock controls, inverse quartic and two T controls, four bidegree-(11,5) final controls; final minimum 1.37701706631e-5. |
| T216-portable.py | PASS: six slot controls; minimum .0056000481664. |
| T217-portable.py | PASS: all 18 controls, minimum >.00004013. |
| T218-portable.py | PASS: all 20 controls, minimum >.00000931; six final signs >.0003569. |
| interfaces.py | PASS: exact rational bootstrap constants, normal and inverse rows, sector/projection bounds, centering and clarified actual-tilt costs. |
| biased_mean.py | PASS: S98zzzt support. Smallest finite curve control .00010609843607; positive tail coefficient minimum .00365182556771. |
| transport.py | PASS: V220/V223 flat moments, derivative F floor, radial polynomial remainders, final cubic and lower-a implications. |

The V220 flat moments are `.176104110555,.128426999471`; V223's are `.174984689830,.127325697341`. The changed radial controls have minima .0321114154554 for V220, and .0189178815299/.120594847527 for V223. The derivative component F has lower bound `.0902907249540`; the other derivative component is the explicitly scoped R270.md reverse-exterior lemma, not R270-covariance.md. Its hypotheses b/2<=a<=b hold in these bands. Its transport/likelihood-ratio argument was read; it is a shared analytic input, not inferred from the new sign runs.

T217/T218 copies only adapt QQ(decimal_string) to exact Fraction numerator/denominator construction for the installed flint backend. T215/T216 mathematical source is unchanged. An initial local biased-mean check used syntactic equality of two differently factored SymPy expressions; after replacing it by expanded difference zero, it passes. Its first log is retained. No mathematical coefficient, domain, selector or accepted claim was changed.

### What remains outside this pass

The core contact/regularity/convexity reduction, R27, raw pressure/exterior identities and the general Cayley variational mechanism remain shared foundations. R296–303 must supply the stated 21–29 covariance/pressure data, including the correctly oriented R193/R245 inverse comparison; the designated other audit owns those. Mid13's R195 specialization and the spectral audit can be combined with this report. The tie15 owner still owns its five repaired exceptional-sector completions and the final n=16–48 assembly. This pass does not independently replay those files or claim the full unrestricted theorem.

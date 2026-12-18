# Quarter-pressure analytic closure

17 December 2026. This supplements `quarter.md` for the **CONTACT-PRESSURE-025** route. It does not substitute the unrelated B180 route, rerun the terminal G313b/G314 certificates, or duplicate the shape and shared high-pressure foundation audits.

## Result

**The quarter-specific analytic prerequisites examined here close.** T270's damping constants now have exact rational interval verification; S29's eight-row feedback is upgraded from numerical sanity to directed interval verification, including its displaced-pencil inlet checks. The continuous R271/R272 pencils and the V281/V282 projection estimates have been independently checked. I found no failed inequality or uncovered pressure join.

Two proof clarifications must be carried forward: retain `quarter.md`'s explicit replacement for the missing T269a, and use the two-sign low-s payment below in T270 instead of its unproved K_s<.08 assertion. Both repairs preserve all terminal constants. This audit verifies the required T269 pointwise and scalar estimates. I also give direct uniform derivative bounds for T270, avoiding any reliance on extending T260b's stated pressure range without a proof.

The result is conditional only on the shared actual-contact, ordinary-stability, odd-spectrum and angular/Gauss foundations assigned to the other audits, and on the already checked terminal arithmetic in `quarter.md`. It is not an independent reproof of those foundations or a claim of equality classification.

## Files and verification method

Owned files are in `replays/quarter-extra/`:

- `interval_core.py`: exact rational intervals, integer-enclosed square roots, Machin pi bounds and Taylor-enclosed exponentials. Branches used by `min`/`max` must be separated; an unresolved interval ordering raises an error. Floats appear only in human-readable output.
- `damping_interval.py` / `.out`: all T270 Gaussian damping endpoints, derivative bounds and angular/displacement rows, including T270a and the S30 special use.
- `s29_interval.py` / `.out`: all eight S29 feedback rows from the independently assembled formulas in the earlier sanity check, now with directed intervals; also the preceding displaced-pencil, W and normal-cost inequalities for rows B–H.
- `quarter_scalar_exact.py` / `.out`: exact rational Bernstein certificates for S28's continuous eigenvalue barriers, R271/R272's operator and polar envelopes, and the V281/V282 integrated price constants. Its printed numbers are **cleared-polynomial numerator controls**, not necessarily the original rational-function margins.
- `pressure_moment_interval.py` / `.out`: T269's pointwise and scalar prices, V276 constants, dimension and pressure joins, V281's Haar block selector, V282's common-plane constants, and S29's two exterior-kernel moments.

All four verification scripts completed with their assertions passing. I did not rerun the original terminal certificate scripts or edit their sources.

## 1. Scope and notation

All assertions concern the same actual positive T133/T240 maximizing contact. Write
\[
 D=da^2+ab-1>0,\quad \epsilon=b^2D,\quad y=a/b,
 \quad\lambda=\Lambda/\epsilon,\quad\gamma=\Gamma/\epsilon,
 \quad\kappa=c/\epsilon.
\]
The pressure is closed \(.22\le b\le.25\). The symbol u in T270 is T/D, not the geometric support; t there sometimes denotes \(\sqrt{1-ab}\), whereas S28/S29 use t=T/D. The scalar integral \(D_b\) is not the defect D. The variables k in S29/S30 are normal-regression losses, not the cylinder rank.

R139/S98s, already independently checked in `pressure-bridge.md`, give model ranks 17–21 in this pressure band. All normalized divisions are on D>0. The zero-defect/round case is excluded by the actual exterior identity and strict model monotonicity, not by a numerical sign at D=0.

## 2. S28 and the S29 entry

### S28's continuous barrier

The exterior lower Schur test starts the mean-tensor estimate at Z≺3.2M, without needing a pre-existing D cap. With that bound the upper inverse comparison gives L≤K(1−y), and the ordinary trace relation gives
\[
 D-b^2L\le1-2L/K.
\]
Since 2/K−b²>0 in this initial range, D≤1 follows. Thus the initial D bound is not circular.

The common Gauss/shape estimate retains both k₀ and T−k₀ in (28.1). In its contradiction argument, Cauchy is applied once to those two shares. The denominator before squaring is positive: K/A<3.2 and b²≤1/16 leave 1−2b²L/A>0. I independently certified the full rational barrier on 1.70≤w≤3.2 and the opposing top-eigenvalue lower bound. Their incompatibility proves Z≺1.70M; it is not a finite sampling in w.

For the radial mean, weighted Cauchy gives
\[
 \operatorname{Var}(s)/b^2
 \le C\{(\eta-\beta)(T-k_0)+1.5Uv\}
 \le C(RD'+A_1L),\quad D'=D-b^2L.
\]
Using D'≤1−2L/K and 0≤L≤K/2 yields exactly the maximum of the two endpoint expressions in (28.4). This verifies the common variance accounting and the two sequential choices of its Young parameters. The directional estimate on the normal matrix preserves its one normal direction; it does not replace a generalized tensor eigenvalue by a pointwise curvature bound. The final normal-direction contradictions at n=.65, and the .615/.610 refinements used to launch S29, pass directed interval checks.

The resulting S28 bounds are valid inputs to S29: in particular T<.89, L<1.27, m>.916, r<.56, λ≤1.71t, F≻.472bI and tangent d≤83.

### The dimension discount in S29 is legitimate

For d≥69, R27 gives y<.606 and D<.259. There the available odd gap is .34, and S29 defines k=.34κ/.40. The products actually used satisfy
\[
 yc\le B^2kD,\quad (2y-g)c\le(2-g)B^2kD,
 \quad c/b\le BkD_0,\quad c\le B^2kD_0
\]
whenever D₀≥.31. For example .259/.85<.31, so the weaker gap is paid by the already smaller dimension-dependent defect. For d≤68, k=κ and the comparisons are immediate. This does not assume a .40 gap before earning the dimension bound.

The displaced spectral-square expansion in S29 §2 retains the same displacement in its center and trace. Its coefficient before D≥p₀/G₀ is negative, as required for that substitution. The top-summand test is decreasing in p₀ throughout the used interval: each row's derivative at its upper endpoint is negative, and its derivative is increasing. The directed interval replay verifies the endpoint margins, the W ceilings, and the normal-loss u ceilings before the scalar feedback. All eight rows then pass with **unrounded intermediate radicals**; row H yields κ-scaled loss <.95305950, displacement coefficient >.37361348 and D<.44227501.

S29's final moving-width step uses D'=D for d≤68 and D'=.31 for d≥69 only in that explicitly marked calculation. The latter replacement is legal because the preceding discount controls c, c/b and the needed y²c factor; it does not replace the actual D in a geometric identity. The displayed polynomial margins are positive on [0,.443]. The Young slope construction therefore yields γ<.98, λ<.60, and T269's improved second inequality gives t<.82.

### S29's sharper exterior moments

I independently checked the moment improvement used in its damped reciprocal chord. The comparison mean from F(.25), F(.75) is >.6368. For the upper mean, simultaneous scaling at orders 0,2,4 gives
\[
 E v^6\le8Ev^4,\qquad Ev^4/Ev^2\le6/(2-p(\sqrt8))<3.784,
 \quad p(v)=av/(1+av).
\]
Keep both \(2Ep(t)\ge Ep(v)\) and \(bv/(1+av)\ge p(v)\), valid because b≥a. The same weighted Jensen and moment interpolation as in T134 now give
\[
 E_{\mu_1}t\le
 \frac{1.5}{\sqrt{2-(1-2/3.784)p(\sqrt{3.784})}}<1.106.
\]
Both constants are interval-certified. For the exact predictor, the fit is the rational function of NF⁻¹ specified in S24, which is self-adjoint in the F metric. The Schur expansion is therefore valid without commutation of N and F. Accretivity bounds its inverse; the remaining scalar function \((u-b)/(u+s)\) is concave and increasing in u=1/x, so its reciprocal chord is a lower bound. The negative regression remainder is paid once. These facts justify the P values in the S29 feedback.

## 3. T269, including the missing-reference repair

The signed pointwise proof remains valid through b=.25. On the opposite-sign part, the two displayed quartics have the stated positive square-completion bounds. On the same-sign part, the vertex and small-support payments are independently enclosed as
\[
 (.05227794,.05226774)<.053,\qquad
 (.04045701,.03986423)<.041.
\]
The remaining large-support payment is <.028. These estimates do not assume a principal-curvature ceiling.

For the scalar payment, the quadratic coefficient of Z² is negative in all five rows. The unrestricted vertex followed by the larger variance-endpoint cost gives, respectively,
\[
 .20785414<.208,\quad .20069299<.201,\quad
 .18614707<.187,\quad .18162483<.182,\quad .17924868<.1793.
\]
These are directed interval bounds, not point evaluations used as a proof over Z. The final improvement of the second inequality follows from a quadratic with negative discriminant, so it does not require λ/t≤.8 when γ≤.98.

The replacement in `quarter.md` for T269a is consequently valid. After R272 has γ<.61, λ<.31 and m>.94, a hypothetical t≥.63 has λ/t<.5. The already exactly checked scalar payment with ρ=.5 supplies C=.175, and the **first** T269 inequality gives
\[
 t\le\sqrt{.305}+.175\sqrt{.31t}<t\quad(t\ge.63).
\]
The right-versus-left difference is monotone on that interval. Keep this explicit repair in a manuscript; do not cite an unrecovered T269a as if it had been read.

## 4. T270 damping and a direct derivative extension

### Pointwise exterior majorant

The one-axis upper majorant is valid because Jensen on the principal-curvature probabilities gives the correct upper bound for the actual exterior integral. Its concavity in θ for q≤3 follows from
\((q+1)\int J^2\le(8/3)\int K\); this implies \(F_{\theta\theta}\le0\) precisely on that stated range. The q>3 tail is handled separately.

After w²=2R_a(z), the ODE barriers are
\[
 w+aw^2/3\le z\le w/(1-aw/3)
\]
where the upper barrier's denominator is positive. Only the lower barrier is needed on the unbounded part. They imply the exponential damping with the stated ψ and the extra rational h factor for L and −L'. Since b≥.22, the normalized damping ratios are maximized by b=.22 **before** applying the Taylor upper polynomial. The latter is convex in y, so only y=.5,1 is needed.

The independently enclosed upper endpoint pairs are:

| Gaussian moment / precision | y=.5 | y=1 | certified roof |
|---|---:|---:|---:|
| k=4, ρ=2 | .70505478 | .70583652 | .706 |
| k=4, ρ=2.23 | .72226941 | .72019168 | .723 |
| k=4, ρ=4 | .80679444 | .81910287 | .820 |
| k=5, ρ=2.23 | .63685635 | .63363615 | .638 |
| k=3, ρ=2 | .69730008 | .69994803 | .700 |

For the lower damping, use positive Jensen bounds for R_a and J_a, then logarithmic Jensen. The resulting lower bounds are >.3259678872, >.4156301751 and >.5562700511. The relevant expression decreases with a up to .25; its derivative upper bounds are strictly negative. On each q interval, the positive q/(1+q)^(3/2) term is minimized at the stated left endpoint (checking also the other endpoint beyond its maximum at 2), while every adverse linear moment decreases with q. This justifies the uniform lower damping, not only the endpoint numerical values.

The radial/mixed partition has no omitted segment: [0,.70], [.70,t], [t,1.105], [1.105,√3], and [√3,∞). There is a small proof omission in the first segment: the printed damping ceiling gives K_s<.0873, so it does not by itself establish the asserted K_s<.08. That assertion is unnecessary. Split by the sign of θ−a. If θ<a, the positive part of .08−K_s is at most .08; θ≥as/1.105 gives the source's .0274 radial payment. If θ≥a, use (K_s−.08)_+<.0074 and Young, with radial cost at most 1.7(.0074)^2/.120 and the same .030(θ−a)^2. Thus the two radial ceilings are .706(.20)+.0274=.1686 and less than .141976, both below .170. These are alternative pointwise cases, not two payments added together. The lower bound θ≥as/1.105 follows from a√d≤√(1+D)<1.105 on the already reduced aperture. In the middle segments the change from K_s to .08 uses one Young payment of .030(θ−a)². For s≥1.105 the sign of θ−a is favorable. At √3 the tail comparison has margin >.036, derivative >−.040 and second derivative >.95, so its quadratic lower bound remains positive for the entire infinite tail.

### Derivatives through .25: explicit replacement proof

The original T260b is recovered in `replays/medium/T260b.md`, but its theorem is stated through .18. Its polynomial derivation can be extended directly. The following bounds remove any need to infer an unstated extension:
\[
 D_b'(v)>.1316\quad(0\le v\le b\le.25),\quad
 N>.1668\quad(0\le a\le b\le.25),\quad D_b''(v)>-.45.
\]
For the first, write the derivative as the integral of r(r+b)e⁻ᶻ² times an exponential over 0<r<z. Its logarithm is bounded below by
\[
 -bz-2vr+v^2r^2-\tfrac23v^3r^3+vz^3/3-v^2z^4/4
       +bv(z^2/2-vz^3/3).
\]
Use the exponential tangent at −1/2 and integrate the polynomial exactly. The result decreases in v; after v=b it is
\[
 e^{-1/2}\left[\tfrac14-\frac{\sqrt\pi}{48}b
 -.3b^2-\frac{53\sqrt\pi}{384}b^3-.3b^4\right]
 \ge .1316318093\ldots.
\]
All v coefficients in the derivative are negative except a term at most \(3\sqrt\pi b^2/32\), which is smaller than \(\sqrt\pi/12\); hence the monotonic substitution is justified.

For N, use its double integral with kernel r and exponential tangent at −.3. The polynomial before the factor e⁻·³ is
\[
 \frac{15\sqrt\pi}{128}a^3b-\frac{a^3}{15}-\frac{a^2b}{6}
 -\frac{9\sqrt\pi}{128}a^2+\frac{3\sqrt\pi}{32}ab
 -\frac b4+\frac{1.3\sqrt\pi}{8}.
\]
It decreases in b, and after b=.25 is concave in a. Its two endpoint bounds are .1670721037… and .1668957146…, so N>.1668. The negative second derivative is bounded by
\[
 \frac{4b}{3(2-bv)^2}+\frac{3\sqrt{\pi/2}}{2(2-bv)^{5/2}}
 \le .44858459594<.45.
\]
The undamped upper bound gives N<.232364<.234. Thus T270's weaker .130 and .155 constants are fully safe.

### The same covariance and the final rows

Choosing χ=4α/3 with α=.08 cancels the unknown support variance exactly:
\[
 (\chi-\alpha)^2(\lambda-2v)+(\chi-2\alpha)^2v/2
 =(\chi-\alpha)^2\lambda.
\]
Both terms come from the same projected covariance; no second variance benefit is introduced. The derivative bound gives the stated comparison of L with the mean slope C, and the remaining expression is increasing in its u ceiling. Every denominator is positive on the row.

Directed interval displacement bounds are
\[
 1.123971811<1.125,\quad .890529436<.891,\quad
 .825821974<.827,\quad 1.163839568<1.164,
 \quad .865351192<.866.
\]
They correspond to T270 rows 1–3, T270a, and the special S30 use. The angular m,r,J,j bounds preceding each row also pass.

The improved abscissa x_*/b>.951 uses S98s on k≥17. The density floor .988 and the rank-average comparison at B(u)+.154u³ have strict margins; they give b√k<1+.312/k, hence
\(b/x_*<1+.812b^2+b^4/8\). This is valid throughout the closed pressure band.

## 5. R271/R272: retain the actual covariance and combine once

R270's compensated factorization is correct for noncommuting matrices. In its notation,
\[
 GL=L^2-aL+C\Sigma^{-1},\quad G=L-aI+CF^{-1}.
\]
Expanding these identities verifies its pointwise covariance cancellation. Also
\(E|CF^{-1}\nu|^2\le c^2(K+\beta^2c/b^2)\).
The ordinary row-Gram bound really implies the Loewner inequality used there: evaluate its symmetrized product on each eigenvector of D₀, where the positive F factor fixes the eigenvalue's sign. No unjustified multiplication of matrix inequalities is involved.

The terms involving the actual normal dispersion must be grouped before inserting its upper bound V. The stated nonnegative coefficient condition is met throughout both pencils. V271's trace estimate extends to D≤.50 here: its quadratic coefficient remains negative, and at J∈[.9375,1.50], B≤.0625 the comparison is <1.68<3/1.50. Thus the reciprocal trace gain is available before the new contraction.

The exact rational continuous checks cover both pencils on 0≤z≤1: size, translation, Gram inverse, top-summand, both L bounds, all three midpoint bounds, normal-trace ceiling, both scalar pressure endpoints, and the A/P/C affine envelopes. The R271 kappa-face and gamma-face contradictions pass. The R272 positive-combination coefficient is θ=.019/.235<1; adding those two inequalities cancels the same kappa variable, rather than adding independent gains. Its gamma contradiction has minimum >.00183.

The V276 odd-shell constants were independently enclosed as follows:

| use | δ upper | Ψ lower |
|---|---:|---:|
| R271 | .107367987 | .0835566969 |
| R272 | .028497661 | .1058747988 |
| S30 | .038561517 | .1050566998 |

V276's factor 32 follows by completing one square over its centered even z_ω after the exact elimination of EPf. The even norm and odd regression remain one joint inequality. This verifies the particular physical use of the gap in these quarter calculations, conditional on the separately audited gap itself.

## 6. V281/V282: one dispersion and one weak plane

### The individual moment identities

For a whitened coordinate r, normal coordinate n and x=Ern/b, stationarity gives
\[
 \mu_4=3+b^2(H-2x-3R),\quad
 R\ge-J,\quad H^2\le V(R+J).
\]
The normal fourth moment is projected onto 1 and r²−1 before being estimated. This supplies its −R²/V term. The upper recurrences
\(\mu_4\le3/(1-b^2/12)\) and \(\mu_6\le5\mu_4/(1-b^2/20)\)
follow by completing b r³n−3r²n² and b r⁵n−5r⁴n² respectively. The sixth-moment projection is also exact: decompose r²n/b into its projection on r and its orthogonal remainder, then complete that remainder. This yields
\[
 (\mu_6-5\kappa_i\mu_4)/b^2
 \le -5(x+H)^2+\mu_4(x+H)+(\mu_6-\mu_4^2)/20.
\]
Thus the moment bounds used by V281 are genuine ordinary variational bounds, not a rotational-symmetry assumption.

V281's H estimate comes from the convex perspective tangent
\(H^2/V\ge2xH-x^2V\). After substituting R_* it has precisely the claimed signed coefficient. The worst retained J coefficient is <.969938409<.97. The product involving the square-root tangent is decreasing in H and R on its enlarged box, so both substitutions are legal **after averaging**. Strict concavity f''<−6 pays the additional angular variance in J when the axes are rotated.

The three integrated line prices pass exact rational certificates for all 0≤D≤.24, including κ ceilings .50, .32 and .285. The same normal dispersion is retained in its two appearances. The compressed inverse Gram Ω is justified by
\(x_\theta(1-x_\theta)-\operatorname{Var}_\theta x=\sum\theta_i^2x_i(1-x_i)\);
no commutation with Σ is assumed.

The updated Haar coefficient .558 is valid. Its two-axis corner minimum exceeds .0012526747, and its three-axis corner minimum exceeds .0015573874. The sorted singleton/pair/triple selection telescopes one maximum square. For D≥.011 the resulting cost is below .44/R₀; for D<.011 that alternative is weaker than the singleton price and is harmless. The two alternatives are maximized, never summed.

### Removing the quadratic on the whole weak plane

The rotational identity for V282 is
\[
 m\overline{(r_\theta^2-2)r_\theta\theta}
 =(3|R|^2/(m+2)-2)R.
\]
Consequently the gradient coefficient is ξμ₆−4μ₄+4 with ξ=.6+1.2/(m+2), giving the Gaussian value 1+18/(m+2). The scalar projection and normal gradient still use the same normal component. The angular debit remains T_W once; it is not divided by R₀ again.

The actual plane dimension is at most 45 and the common q weight is <.75. Both H and R slopes are negative; the worst H slope is below −.06463. The two corrected denominator coefficients are below .826 and 17.14 by exact rational certificates. The endpoint proof of the spectral support line is valid because its left side is concave and right side convex. The nonuniformity estimate uses one lower bound for r_+ and therefore an upper bound for r_−; its substitution has the correct sign.

When the final numerator is positive, H_s>0 and the plane is nonempty. Then m≥16DH_s/Y_+² justifies enlarging the denominator as printed. Without positivity, that substitution would not produce the asserted lower price. The normal-dispersion loss is <.009 and the angular multiplier is <2.041. Thus (282.1) is a valid alternative on the unchanged dual functional. S33 may use it as in the already audited terminal assembly.

## 7. Pressure and dimension joins

There is a single continuous entry chain:

1. S28 gives d≤83 and the broad moments.
2. S29 gives D<.443, γ<.98, λ<.60, t<.82 and κ<1.123 before resolving the gap discount.
3. **T270a**, not T270 row 1, applies to those values and yields y>.67. The dimension identity then gives d<65, so the .40 odd gap applies and κ=k<.954.
4. R271's actual hypotheses now hold: D≤.50, γ≤1, λ≤.60, κ≤1, t≤.85, and 1−y>.373γD is stronger than its .33 requirement. It gives the stated .34/.70/.37/.66/.69 bounds.
5. T270 row 2 applies because κ<.66<.84. Hence y>.76 and d≤46.
6. S30 gives κ<.45 and 1−y>.583γD. Its .49 gap is now available. The exceptional d≥34,D≤.11 possibility is excluded by the separately verified T270 special row, so its stronger overlap use is justified.
7. R272 applies with its weaker κ≤.46 and .57 displacement requirements. It gives D<.24, γ<.61, λ<.31; the explicit T269a replacement gives t<.63.
8. T270 row 3 gives y>max(.78,.951−.827D). For D>.215 the linear bound is weaker than .78; for a hypothetical y≤.78 its preliminary regression forces D<.153. Thus the split leaves no gap.
9. These outputs imply V281/V282's lower y=max(.75,.950−D), upper displacement .575γD, κ≤.50, matrix floor .490b and inverse Gram ≤1.22. They also meet the T271/T272 reciprocal and S33 terminal inputs used in `quarter.md`.

All pressure inequalities in this chain include b=.22 and b=.25. The endpoint .22 is handled by this route without taking a continuity limit from the lower-pressure proof. The scalar rank gates in fact rule out a contact precisely at .25, but no such simplification is required by the closed-domain calculations. D=0 is not divided through anywhere in the physical argument.

## What remains

No additional quarter-specific analytic estimate from the list in `quarter.md` remains unchecked by this follow-up and the named shared audits. Carry forward the explicit T269a repair, the low-s two-sign payment, and the derivative-extension proof above. The remaining synthesis obligations are to use the same actual contact and the same fields when combining this route with the independently checked terminal certificates, and to retain the shared regularity, ordinary-stability, odd-spectrum and Gauss/shape lemmas with their proved scopes. This report does not turn those separate prerequisites into an unconditional theorem by itself.

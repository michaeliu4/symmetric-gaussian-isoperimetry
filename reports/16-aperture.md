# Independent k=16 aperture and integrated-input audit, effective n=17–27

2026-12-17. Review only. Frozen source: `base-edition`, src. Owned evidence is in `../replays/mid13/`; original sources and other audit lanes were not changed. This report recovers the completed checks whose logs were saved before the earlier process ended, and adds the R185 rank/clock replay and final endpoint checks. It does not repeat the k13 or k15 verdicts in `mid13.md` and `15-aperture.md`.

## Verdict and exact boundary

**The aperture chain passes for the 16/17 contact at every effective n=17,…,27, under the stated positive-contact, smooth compact convex core, ordinary stability, spare-line and common moment hypotheses.** Here tangent dimension is always d=n−1. The applicable source chain is S98zzza §§1–2 (n17), S98zzzc §§1–2 (n18), B185 (n19), S98zzze §§1–2 (n20), R280 (n21), S98zzzg §1 (n22), R284 (n23), R285 followed by R286 (n24–25), and R287 followed by R289 (n26–27). The R279 normal/width input is valid for n18–25; R287 improves it for n26–27. S98zzt supplies the common normal/shape comparison.

I checked the geometric implications behind the scalar tests, including the complementary normal mass, dimension-aware Cayley trace, translated square, support hinges, reference-weighted clocks, reciprocal price and noncommuting feedback. I also checked the integrated conclusions of R192–194 needed by this chain and the R193 low-ratio selector. The corrected inverse tangent itself is independently covered by `inverse.md` and is used in its corrected orientation here.

**In particular, n22 has the stronger Gamma<.0118, ||aM||<.465 and Sigma>.837I needed by the R282/S98zzzg spectral consumer.** The coarser R282 residual bound R<.0122 is not substituted for Gamma. The first-pass odd-lift algebraic error identified by the spectral auditor is outside this report; use its repair in `16-odd.md`.

These are necessary input estimates, not standalone contact exclusions or a proof of the full prescribed-value theorem. Final scalar/frame coverage is in `tie16.md` and `frame-analysis.md`; odd spectral and position-projection arguments are in `16-odd.md`. Global contact construction, compact/smooth reduction, actual pressure interval, common Jacobi/moment identities, the cap d≤47, and the shape/angular inputs are supplied by the corresponding foundational reports. No implication is claimed beyond those hypotheses. No new unresolved aperture gap was found.

Two source cautions must travel with the result:

1. R185's Case II summary says the second chord-test minimum exceeds .0240; its own exact script gives **.02276480822903346** on y∈[.73,.75]. It is positive and the conclusion is unchanged, but the printed margin is overstated.
2. `R192-exact-replay.py` is an earlier, unrelated angular-transfer program, not a verifier for current `R192.md`. Likewise, the older long R193 filename must be corrected by R193a/R300. This audit uses current `R193.md`, with **Sym(N M0^{-1})**, where M0=EA, not Sym(N F^{-1}).

## 1. Notation and dependency order

For the apertures, N=Eννᵀ, F=EYνᵀ=aM, M0=EA=F−bN, Z=EA², Sigma=EYYᵀ=I−N+bF, a=1/Eu, epsilon=a², B=b/a, and S=E|Y−ν/a|²=d+B−a^{-2}. Write D=epsilon S, Lambda=1−ab−Eq, Gamma=Lambda+R, and R=tr(Z−N+bNF^{-1}N). In R185/R192–194 the letter B instead means ab; their L=Lambda/b² is not the aperture variable l=Lambda/(a⁴S). The audit keeps these conventions separate.

The needed order is: common moment/angular estimates and corrected R184 → R185 and R192 → R193's L/T<.870 plus R194's threshold-free reflection → R279/R280 → dimension-specific apertures. For n26–27, R287 first proves N, width and the coarse R ceiling; these supply R288's spectral calculation. Only then does R289 feed that new odd gap back into N/F and Z/M0. The refined R289 output is not used to prove its own spectral premise.

The shared angular reports independently establish S98zzt's same-form covariance and exact polynomial controls, the R180/R184 weak-axis mechanism, and R265/R266. I inspected that use and ran a copy of S98zzt's BigInt replay with explicit positivity assertions added (`S98zzt-exact.js`); all controls pass. This addition prevents a printed negative minimum from being mistaken for success.

## 2. R185: refined rank cap and four radial clocks

The exterior integral is divided by the actual reference kernel K_x before taking the logarithm. Its mean is one at the hazard match, so Jensen gives a nonpositive mean logarithm. Integrating its exact derivative produces

`Lambda + omega E_mu1 W(t) <= (b+omega)(x−a) − omega (x−a)^2 E_mu1[(b+t)/(1+xt)]`.

The tail kernels have monotone likelihood ratios: increasing a or b, or decreasing x, moves both radial laws down. Thus the four extreme triples printed in R185 control omega>.680, omega<.735, E_mu1 t<1 and E_mu1[(b+t)/(1+xt)]>.90. The actual hypotheses are the rectangular box .143≤a≤.229, .143≤x≤.254, .22≤b≤.254. The original y strip is a sufficient way to enter the box, not an additional constraint. This is why R284–287 may reuse the clocks at their higher y values.

I inspected and ran the frozen `R185.py` unchanged. It clears denominators and uses exact integer tensor/Bernstein coefficients; square-root bounds use integer square roots with outward rounding. Decimal constants become exact rationals before arithmetic. The four integration-by-parts polynomial minima are 2.26531695104e−6, 1.0009883743585405e−5, 9.88669060096e−6 and 9.96884e−6. Positivity of p(0), −H(0) and the derivative polynomial gives the two integrations by parts with vanishing Gaussian endpoint term. No numerical quadrature of an exponential is used.

For Case II, the weak-axis comparison is the already checked R180/R184 argument with updated costs. The extra normal block costs are justified by ||N||<.356, ||Z||<.283, a tr C∈[.981,1.037], the low/cross split, and the same symmetric fit. Independent endpoint checks give d_J(1−.356)>1.230, cross cost<.75, extra-square cost<.66 and the stated g floors .4887/.488. The seven exact row tests include both convex chords, the quartic remainder and the final signed gap. Minimum margins are respectively .0141806563, **.0227648082**, .0001007549406 and .0008994511924. The Case I replay also passed, but it is not used to enlarge this report's k16 verdict.

Below y=.655 use corrected R184a's da²≤2y; above .84 use the independently checked descending R184 rank tiers. This covers the full y range, including the joins. It yields da²<1.318, sharpened to 1.314 for y≥.785 and 1.304 for y≥.805. The increasing positive-denominator fractions for T are checked at all piecewise endpoints: their maximum is .35222822092644546<.353. The R184 preliminary upper-a gaps used by R285/R287 are positive: .0004028323, .0008719869, .0006738596 and .0001975067 for n24,25,26,27. See `R185-replay.log` and `endpoints16.log`.

## 3. R192–194 integrated implications

### Relative displacement, R192

The important tangent is at q0=1−ab. From the common Jacobi and R271 inputs, the two Young completions give T<.88D, D<3.62T, sqrt(j/T)<1.722 and the signed bound (192.4). A sharper retention of the same completion gives T<.612D+.332L for R280; this is not an induction or a second variance reserve.

The q tangent is applied to the nonnegative coefficient theta F_a after splitting `g_a−aF_a + theta F_a`. It is not multiplied directly by a signed theta−a. The global tangent property comes from concavity up to q=2 and decrease beyond it, with nonnegative tangent slope at q0. Reciprocal-curvature concavity is the **Rank R156** source, not the unrelated asymptotic R156 file. For the remainder, the transported nonnegative density is dominated by exp(−w²/2): maximize in X and differentiate the resulting logarithm in aw; its derivative is at most 1/2 and a≤b. This justifies the Gaussian envelope used for g_a−aF_a.

The .196 remainder follows by clearing denominators: the retained cubic has positive cubic coefficient and positive quadratic remainder by discriminant. For s>3 the Gaussian part is <.117 and the additional reciprocal-tail loss is <.019 of the same relative weight. This is enough to retain the stated .196. R270's radial derivative floor is independently verified in `cap-transfer.md`. The remaining Jensen lower bound is decreasing up to xi=.25, where its third-degree exponential Taylor lower bound is positive and sufficient.

`integrated16.py` independently obtains F_a(q0)<.129395470874, −g_a'(q0)<.177323917049, the curvature derivative contribution>.091964654513 and D'(xi)>.134257100812. It yields c−a<.456166797256D and <.629061758794T. The exact rank identity has coefficient at most 8.015, hence S>.214(n−r) and T>.115(n−r)a². This establishes the lower-a inputs used later; the absolute low-dimensional corollaries retain the stated n=17 exception.

### R193 inverse and the two ratio ends

Use `inverse.md` for the corrected inverse tangent and common defect U≤(2+d/16)R. Both the pressure gain and complementary inverse loss involve the **same** R; they cannot be optimized as independent budgets. Integrating the positive scalar chord over the compressed curvature law gives (193.5).

For the high-ratio reflection I re-evaluated R266's four arms with r0=.386 and c=.73 throughout, including the last arm. Their costs are .129125203149, .129355206817, .129002761925 and .130223390311, all <.13024. The tail coefficient is <.010066585625, hence <.01160 after division by .870. Therefore R>.386Lambda when L/T≥.870. The coefficient of R/(b²T) in the resulting inverse upper bound is negative; its endpoint gives V_A/T<1.058535144020. Together with Lambda/T this contradicts D/T>1/.88, proving L/T<.870.

For 0≤L/T≤.390 I checked the direct G196a selector separately. If Y=z alpha−aPi, then

`Q V_A − E[q|Y|²] = Lambda² + a² Var(u) >= 0`,

and E|Y|²≤V_A follows from scalar Cauchy on H²/q. The weighted/unweighted alternatives are combined by a convex combination, not added as two separate directional gains. The singular Y=0 set has equal curvatures and G=0, so the zero convention is valid. The H comparison is a Young inequality with t=sqrt(1−ab)≥.967. The resulting polynomial gap is bounded below by

`.0208 − .0751 r + .1191 r² + .0037 gamma > 0`.

The coefficient comparison and its positive quadratic minimum are checked exactly in `integrated16.py`. This validates R193's integrated low-ratio conclusion; it does not supply the separate derivative or scalar prices required by a full selector.

### R194 reflection and selector interface

Removing the ratio threshold from the same reflection calculation gives

`R/b² > min(.386 L, .3993 L − .0101 T)`.

Consequently R>.37Lambda whenever L>.390T. This is the only R194 conclusion needed for R280/R284–289; no use of R194a's numerical selector is hidden in the aperture.

I also checked the integrated reduction in R194 §§1–3. The actual noncommuting field is `Lmat=M0^(1/2)(C−aI)(I−bC)^(-1)M0^(-1/2)`; no extraneous trace constraint is imposed. The tilted positive law for (194.1), Frobenius/chord bound and regression fit for (194.2), and the two independent trace/seminorm estimates for (194.3) have the stated signs. In particular P and N commute, but neither is commuted with M0. The lower trace estimate uses U≥R before multiplying by −a; the second bound is the reverse triangle inequality in the positive seminorm M0/b−.477I.

The G171 direct-sum completion works with the centered field (1−epsilon)(Y−EY); it needs no Lmat:D=0 condition. Writing its exact cost as `−e Q_c(theta,1)+E[(theta−mu p)(g+ep)]+mu(r−ev)` gives the displayed H1/H2 bounds, including e=0 and epsilon=1. The projection removes one normal column and the longitudinal alpha component. Thus w≥1.50q pays one column, not two, and weighted Cauchy gives the single `(g0−e q0)^2/I_w` gain. T169 row 1's universal pointwise weights and q/w bound were proved on [0,1], [1,6] and the positive-coefficient tail beyond 6. This does not import T170's restricted small-pressure supply theorem.

The reset denominator is positive. For chi=clip(x,[1/4,1/sqrt(15)]) and S0²+bxS0=1, chi S0 decreases off the active interval and xS0 increases inside it; its global maximum is at most 1/4 and minimum exceeds .2274. The derivative and oscillation bounds in R194 follow, and the signed primitive price is .026452653334<.0266. The +.012G reserve is used once: T169's −(.120+.012)G becomes the net −.120G in R194. `endpoints16.py` records these final reset checks. No claim is made here that the R194 numerical criterion alone covers the intermediate sector; that belongs to the selector audit.

## 4. Heavy normal directions, width and dimension-aware Cayley

R276's upper F envelope follows by conjugating the full position/normal Gram inequality, taking the operator square root and conjugating back. The lower F≥.40F_* comparison gives an inverse secant on [.40,1]. These steps retain noncommutativity. In a top N eigendirection, the resulting linear lower bound for its Z moment is then inserted in the tangent of the **sum of two perspectives**, one for the direction and one for its entire orthogonal complement. Dropping the complement would not prove the stated threshold.

For R279's damped companion the same tangent is at m(1+c),m(c−a). Its z coefficient is positive, B0/A0<.31, and the .635c² slope satisfies the printed comparison using a≥.19. The lower cubic bound decreases with a; the damped-width contradiction increases after the split. `width16.py` checks both endpoints for every n18–25, with minimum cubic margin 7.3841364e−5 and minimum damped margin 7.6625996e−5.

The width proof is an exact integration-by-parts identity for the odd solution F'(x)−xF(x)=1. Replacing f(x²) by f(h²) has a quadratic error bounded by 3b²(f(h²)−1)²/(16h²). N≤.73F controls the cross term. All positive-series bounds through term 10 plus twice term 11 give a contradiction to a directional half-width h. Convexity and central symmetry then identify the minimum half-width with the support/inradius floor. This last geometric step is essential; the inequality is not a claim about arbitrary nonconvex stationary hypersurfaces.

For n17 I use this same ODE with N<.208 to prove u>1.34; its right side is .781513361162<1. This bypasses the less transparent exponential-width display. In deriving M<1.82 retain the sharper S<1/1.529, rather than replacing it too soon by S<.656.

R280's paired covariance constant .328 is obtained by fixing (1+y)(1+z), applying AM–GM, and optimizing the resulting scalar function; it does not require scalar simultaneous diagonalization. In every dimension-aware Cayley calculation the trace budget retains **abS+d Lambda**. The high-dimensional shortcut da²≤1 is not used. The variance is taken in an eigenbasis of the mean Cayley matrix: spectral laws in each slot have the required mean, and the sum of their variances is exactly the matrix variance. This justifies the translated pair covariance estimate in R285.

R286/R287 change alpha=.965a or .970a **only in the damping**, retaining epsilon=a² and normalization a³S. The three exact antiderivative minima are .00039590348, .000218698 and .00040679930018. The .60/.72 paired covariance polynomial controls are the already completed `polys15.py` checks of those same formulas; the additional .59 control is in `clocks16.py`. All are full interval coefficient certificates.

The hinge argument uses the drift equation tested against the positive part at its actual support; ordinary centered stability gives the −2(Ef)² lower bound. The scalar p-dual is convexly interpolated on [.270,.88,1] or [.264,.88,1] and used at the same boundary point as the curvature variable. The radial budget and the hinge are linked through the shared l, rather than independently spending its upper bound. The coefficient of l is decreasing before the endpoint substitution; the exact checks include 1.20z>a0². The resulting contradiction margins are:

| step | clock margin | hinge margin |
|---|---:|---:|
| R286 n24 | .0060318271 | .0132884151 |
| R286 n25 | .0024103585 | .0058452301 |
| R287 n26, first | .0132424545 | .0111013513 |
| R287 n26, second | .0051599517 | .0104170800 |
| R287 n27, first | .0083699708 | .0325688707 |
| R287 n27, second | .0024245978 | .0340844010 |

These use unrounded endpoint expressions and therefore need not equal the weaker printed table margins. The two successive R287 rows are applied in order; their union excludes the whole assumed upper-a interval.

## 5. Final inputs, including the n22 interface

The early aperture passes give n17 S<.654022236757, lS<.493722668924, N<.208, Sigma>.899870805369I, Gamma<.003050029739 and reciprocal price<.0114; n18 S<1.331557923 and lS<1.072368672; n19 S<2.027437995, lS<1.732541220 and **epsilon S<.1194567648<.12**; n20 S<2.693602694, D<.1554438, T<.136790544<.137 and Gamma<.012243673372. The n20 T bound uses the tighter product, not merely .88 times the rounded D<.156.

The following later table is independently checked by direct rational endpoint substitution after the aperture proof. N is its operator upper bound; u is its pointwise lower bound. The last columns are strict upper bounds. For n26–27 the covariance lower bounds already include R289.

| n | a interval | N< | u> | Sigma> | Lambda< | Gamma< | reciprocal price< |
|---|---|---:|---:|---:|---:|---:|---:|
|21|(.21736,.2374)|.233|1.400|.847I|.00646|.0103|.01075|
|22|(.21226,.2347)|.247|1.375|.837I|.007553|.0118|.0124|
|23|(.21367,.2324)|.260|1.350|.829I|.00850|.01330|.01382|
|24|(.20984,.22573)|.271|1.330|.822I|.00949|.01446|.01504|
|25|(.20620,.22290)|.281|1.310|.815I|.01043|.01591|.01656|
|26|(.20276,.2201)|.264|1.340|.844I|.00994|.01469|.01420|
|27|(.19948,.2174)|.273|1.327|.836I|.01072|.01586|.01550|

The reciprocal price means max{E(1/p−1)²,E|grad(1/p)|²}; the same normal coefficient must be used in its denominator. The final M lower coefficients multiplying I+2N are .511,.517,.521,.537,.544,.551,.557, respectively. The independently bounded M upper norms are 2.085459, 2.184577, 2.212825, 2.288120, 2.359365, 2.345227 and 2.413444. Thus all the stated rounded M endpoints consumed by the frame calculations are valid. `endpoints16.py` also checks every epsilon, B, S, D and p endpoint for n21–27.

For **n22** specifically, the first Cayley step gives S<3.990262834, so a<.236; the second gives S<3.872347667, contradicting the assumed a≥.2347. The Lambda split at .22842 yields Lambda<.007553 and vS<1.387244400<1.39. For a≤.23 the first R280 bound gives Gamma<.0116; for [.23,.2347], the .62/.38 convex combination gives **Gamma<.011774056504**. The normal envelope at .247 gives **||F||<.463698255024<.465**, and Sigma>I[1−.247(1−.25083/.73)]>.837869876712I. With lambda=1.546 and beta0=.86, these imply the consumer

`q0 <= b²[.0118 + .14²(.465)/(4b)] / [(.546)²(.686)(.837)] < .00784`.

The numerator is increasing in b, so substituting b=.25342 throughout gives .007800498484. Even the less sharp separate-endpoint substitution (upper b outside, lower b in the inner denominator) suffices. This verifies the exact n22 input missing from a reliance on R282's coarser residual ceiling.

## 6. R287–289 feedback and simultaneous use

Before the new spectral gap, R287's recentered angular price gives T<.604D+.290L, hence T<.809D. For Lambda<.04514D one must use the **unrounded** factor .604/(1−.290·.87); replacing it prematurely by .809 loses the printed last digit. The independent check retains the correct order.

The heavy-direction contradictions prove N<.264/.273. Their width ODE values are .990517240359 and .996853776972, yielding u>1.34/1.327. The normal envelope gives F<.476/.482, and R280's first bound implies R<.052D<.01388/.01477 before R289. These are precisely the noncircular inputs delivered to the odd-gap auditor for R288.

Given R288 sigma=.55/.54, the two whole-matrix regression bounds are those independently derived in `inverse.md`. In R289 the scalar endpoint function h_v has increasing f²h_v', so its maximum on [.119,F0] is at an endpoint. This gives N≤.610F/.626F. For the Z estimate, test an arbitrary unit vector e and use eᵀNF^{-1}Ne≥(eᵀNe)²/(eᵀFe); this is a scalar Cauchy bound and does not diagonalize N with F. It gives Z≤.646M0/.663M0.

The second inverse-curvature moment keeps the positive tilted masses in the compressed M0 law. Its lower bound may be negative after estimation, so the proof retains its independent nonnegativity before replacing b by its lower endpoint. The exterior chord then yields one simultaneous inequality Z0 Lambda+R1R+QD≤Xh−Yh². Both Gamma and Lambda are derived from that same inequality and the earlier upper inverse moment. There is no extra residual reserve.

The exact endpoint maxima are:

| n | N/F endpoint | Z/M0 endpoint | Gamma | Lambda | vS | reciprocal |
|---|---:|---:|---:|---:|---:|---:|
|26|.609485583083|.645264162492|.014678728597|.009932317968|2.287419502|.014188470772|
|27|.625209802557|.662808607086|.015847584830|.010707232232|2.588442308|.015482405551|

The low-ratio Lambda coefficient is .017057236221<.01706; in the other branch R194 gives R>.37Lambda. The remaining variance split is justified by monotonicity of D/a⁴ through its split point. These statements establish the stronger V208 n27 inputs a<.2174, M>.557(I+2N), N<.273, N≤.626aM, Sigma>.836I and reciprocal price<.01550, subject to the separately audited R288 gap. Frame/operator constants and q0 are not duplicated here.

## 7. Evidence and limitations

All decisions in the authored Python checks use Fraction/SymPy rationals and directed integer-square-root bounds. Floats occur only in printed diagnostics. R185's unchanged code uses exact SymPy rationals and object-integer tensors. S98zzt uses BigInt. Earlier exploratory failures are retained as `*-first-run.log`; they were issues in newly authored checks or over-rounded substitutions, not unreported failures of a source theorem. Final successful logs and hashes are indexed in `16-APERTURE-MANIFEST.json`.

Principal replay files are `S98zzt-exact.js`, `R185.py`, `width16.py`, `aperture16.py`, `feedback16.py`, `clocks16.py`, `low16.py`, `integrated16.py`, `endpoints16.py`, plus the already completed shared-formula `polys15.py`. Each script was read before execution; no external model request was made. Original R185 source, script and archived output are preserved alongside the fresh replay log.

The usable result is the full conditional aperture package for n17–27 and the explicitly stated R192–194 integrated implications. This report does not replace the global foundation, the spectral repairs, the final selector supplies, or the central/exceptional interval-coverage checks. Those are separate dependencies rather than unresolved local arithmetic in this aperture chain.

# Independent large-dimension 16/17 audit

Date: 2026-12-17. Scope: R294/T207 at actual positive maximizing paired-hazard contacts with effective `28≤n≤48`, plus the spatial-carrier, angular-projection and mixed-tail interfaces specified below. The spatial bounds often permit `27≤n≤48`; R294 uses the narrower range after the separate n=27 exclusion.

This report owns `replays/cap/large/` only. The tie16 reader owns the low-dimensional moving-frame programs, R194a, G246, R292/R292C, the mean bounds. The early_high reader owns the high-angle and final scalar tails. The mid_high reader owns the remaining derivative sectors, including the T201 wedge and Transport T202/B200 plateau. The spectral reader owns G213–242. No claim below substitutes this audit for their reports.

## Superseding correction

**The original T208, T209 and T210 programs and their `-checked` copies are historical.** The coefficient subtracted in `hgap` is exactly 42223/64000. Converting the compound decimal through the old grid can miss it, so the earlier Q32 counts cannot certify the reciprocal tails. Use `release/checks/additional/` for the corrected calculations and `release/checks/reciprocal/audit.py` for the independent rational enclosure. This correction concerns the three Q32 tails. For the separate floating-point comparisons, `release/checks/affine/` provides additional tests on 21 binaries.

## Earlier assessment

The R294 single-field ledger and the final T207 **amended** coverage map are analytically consistent. I independently reconstructed the stability mean identity, drift cancellation, clipping debit, ordinary dilation allowance, and the location of strictness. The complete low-angle mixed tail R203 checks analytically; T208–210 replay successfully with the stated counts, including the infinite-radius endpoint. The G243/R290 carriers, G244 lower-support comparison, G245/G245a fourth-moment comparisons and two B197 near-tail uplift checks pass. All assigned R202 and angular-projection replays have now completed; their final output checks and exact comparison counts are recorded below. There is no unfinished finite run in this audit scope.

The conclusion remains conditional on the other teams' listed local derivative/spatial signs and on the shared global/contact/moment hypotheses. This is not a new pressure-band theorem, equality classification or acceptance decision.

**Important separation:** R296–303 are later **15/16 (k=15)** aperture and spectral branches. They do not supply the missing k16 spatial or derivative sectors in R294. Their reusable inverse/Gram identities were checked separately in `inverse.md`; no k15 interval or rank claim is imported here.

## 1. One physical field and one global ledger

Use the V174 actual chord and the physical field of amended T207 §§1,4,5. The support blend starts at `.25`; the moving shoulder starts at `.25820`, strictly greater than `1/sqrt(15)`. Hence the short intervening interval has the changed offset derivative while its threshold remains constant. This interval cannot be deleted or assigned the wrong offset slope.

Both pressure additions are required: Rank R202's short tent and Transport T202's high-angle ramp with its constant plateau after `s=2.65`. They have different supports and do not replace one another. V176's angular primitive persists outside the radial support of its height lift. T201's decrement uses its own derivative and has disjoint support from the V176 lift. Local multiplier, tangent and clip choices in the proofs are algebraic witnesses, not changes of the differentiated global field.

The local variables are `q=s²=|A|²`, `alpha=A/s`, `x=tr alpha³`, `z=a tr alpha`, `p=au=sz+B`, `B=ab`, `J=(q−1)p+B`, and `delta=q−1+bsx`. These differ from moving-frame B/L conventions in earlier dimension-specific notes.

The normalization `s>0` is legitimate on the compact essential core. Indeed `H≥0` and the support identity imply `D H−H=−q(H+b)≤0`. The strong minimum principle and compactness exclude `H≡0`, hence `H>0` and `s≥H/sqrt(d)>0`. Thus no unhandled flat-curvature stratum is introduced by dividing by s. The global hypotheses supplying a smooth compact convex essential core remain separate.

### Ordinary stability and the mean credit

Let `m=Ef`, `p=au`, so `Ep=1` and `L p=2p−B`. Stability of `f−mp` gives exactly

`E|∇f|² ≥ E[(q−1)f²+2(f−mp)²]+B m²`.

Consequently the expectation of R294's f-terms, including `B(m−f*)²`, minus `|∇f|²` is at most `f*²Λ`, where `Λ=1−Eq−B`. The cross terms in m cancel. This is one stability test and one mean credit; the square `B(m−f*)²` cannot be used as an additional independent allowance.

### Drift cancellation

With `Ps=P−zsF−cJ`, `Pv=sF−U+cs delta`, the two drift equations are

`D s=K/s−s delta`, `D(sz)=−J`.

After integration, their derivative terms are `Ps s delta+Pv J`. The exact relation

`sz delta−J=bs²(zx−a)`

reduces this to `s delta P−bs³F(zx−a)−UJ`. The skew terms cancel exactly. This is the negative of the matching scalar terms in R294. The cancellation is independently expanded in `analytic-checks.py`.

The primitive has integrated contribution `3bE[s³ .38(chi−1/sqrt(15)) V]≤0`, because `chi` is projected to the interval ending at `1/sqrt(15)` and `V≥0`. Its derivative costs still have to be paid at every radius. The Gauss identity is used once, with constant weight, after all local derivative tests yield

`Kcal+.04675 PGauss−.006K≥0`.

Then `E Kcal≥.006 EK+.04675 EG`. An unsigned `.035K` test suffices because `.006+.62(.04675)=.034985<.035`. There is no local Gauss integration and no second `.012G` or `.03475G` allowance.

### Clipping and the dilation allowance

The clip is not differentiated. Each local scalar proof must pay the debit for its own clip, while its derivative is bounded by the common 2.10 reference metric. At clip 1,

`Sc=Σκ(κ−1)+ ≤ s(s−1/max alpha)+ ≤ s[s−(4−x)/3]`

on the stated switched tail. The last inequality uses `max alpha≤x^(1/3)` and the tangent lower bound `x^(−1/3)≥(4−x)/3`. Switches above `4/3` ensure the displayed majorant is nonnegative. Thus the `.08` tail debit covers `.072Sc`; similarly `.16s(s−.80)` covers the far-tail debit at clip .80. These are replacements for one debit, not additional penalties to be counted again.

The underlying T186 transfer also checks directly. Complete each principal-direction square against the same constant regression matrix `Rh=H(M−bZ)^{-1}`. Replacing its metric by `E[A(1−b min(A,L))]` returns exactly one positive error `b² EΣκ(κ−L)+|Rh e_i|²`. The derivative weight is `1+bκ/[1−b min(L,κ)]`, including when κ exceeds the clip; replacing it by the bare reciprocal denominator would be wrong. This argument is pressure-independent once the metric is positive.

I also checked the S98zzu noncommuting norm reduction. Its order-interval contraction is obtained from `0≤(u−l)^{-1/2}(K−l)(u−l)^{-1/2}≤I`. The subsequent completed-square identity compares the same J-metric on both sides before substituting its lower and upper bounds. The BigInt polynomial replay passes all four rows after adding explicit exact-positivity assertions; the smallest k16 determinant/t control is `1.29296592e−7`. The actual amended height meets the hypotheses: V176 lifts only the low arm by at most `.003278r`, whose maximum `q(h−.90)` remains below `.07859`; the high arm is unchanged. The T201 decrease has height greater than `.81`, preserving the lower hypothesis. These scalar bounds were reconstructed independently. Thus the `.072` clipping price is validated conditional on S98zzt's supplied matrix/moment aperture, without claiming monotonicity of a noncommuting norm under a height decrease.

Ordinary support stability gives `2E(p−1)²≤Λ`. Since `0≤f*≤.49`, the single nonnegative term

`Delta_f=2(.49²−f*²)(p−1)²`

satisfies `E Delta_f≤(.2401−f*²)Λ`. Adding it globally is harmless on patches where the stronger scalar sign did not need it; it is still charged once.

The resulting bound is, for each of the two fixed options i,

`4(1−EY)≥E[Wi+.003 D_x+.006K]−.2401Λ`.

The R193/R194a **global** disjunction then implies `EY≤1`. The contradiction comes from the strict paired-hazard tube inequality `EY>1`, not from demanding strict positivity at every spatial point. There is no pointwise selection of whichever integrated price happens to be smaller.

## 2. Amended derivative coverage and the infinite mixed tails

The open entries in the original T207 table are superseded by §§4–5, with the amended field. They are historical open entries, not current missing rectangles. Conversely, reading only the final sentence of §5 is not a substitute for verifying its cited local tests.

My own tail checks cover:

| sector | source | effective scope |
|---|---|---|
| `x≥.38`, mixed high support, small slot, `s≥2.4` | T208 | `.65≤z≤.96`, `t≤.50` |
| `.14≤x≤.25820`, mixed support, `s≥2.4` | T209 | all remaining singleton/distinct slots |
| `.25820≤x≤.38`, low mixed support, `s≥2.4` | R203 | `z≤.745`, all slots |
| `.25820≤x≤.38`, high mixed support, `s≥2.4` | T210 | `.745≤z≤z0`, `t≤.50` |

B196 provides the complementary pure and large-slot tests. A distinct triple is covered whenever one of its slots falls into the small-slot test, or otherwise by the large-slot test. This exhausts the slots, including the four-way seam at `x=.38,s=2.4,.65<z<.745`.

T208–210 use `lambda=1/s`, include `lambda=0`, and bound fractional powers by corrected integer comparisons. Therefore their signs cover arbitrarily large finite s, not a truncated tail. The cells straddling `1/2.65` overlap; the appropriate one-sided formulas agree in field value at the kink. Lipschitz equality-set derivatives justify choosing one applicable formula at each seam.

### Independent analytic reconstruction of R203

For a singleton slot `t=alpha_i`, its homogeneous jet satisfies

`K_i≥2(1−t²)/(1+2t²) w²`, `d_x²≤V K_i`.

The first is weighted Cauchy with weights 1 and 3. The second follows by projecting off the unit vector alpha and using `|v−w alpha|²≤K_i`. R199's moment bound gives `t≤.62` through x=.30 and `t≤.69` thereafter. It follows that the w² coefficients can be relaxed to `.696` and `.536`; variance gives `V≤.69²/4<.120`. These constants have been rechecked exactly.

At reciprocal radius `u≤5/12`, the printed low pressure arm, high arm, blend and hinge estimates give `A>−.140`, `H>.509`, and `H>.666` for `z≤.60`. I checked the blend derivative and its monotonicity, the rational-power endpoint bounds, the two hinge sums, the bound `N<.590`, and the resulting `C>1.78`, `|L|<.433`. In particular the high/low hinge sums are less than `.099523957` and `.035112941`, respectively; the latter is also the T209 allowance.

The essential cancellation is to differentiate the common blend before shifting U. Write `X=beta Y`, `C=f−Z−N`, `L=L0−zZ`, and `J=2XN−Y(f+R)`. Completing in the support jet leaves

`Atilde=A−L²/(4C)>−.167`,

`Etilde=3 df r u²+XzZ+YL[2beta(f−Z)−(f+R)]/(2C)`,

`P=Y²[(f+R)²/(4(f−Z))+N(2beta(f−Z)−(f+R))²/(4(f−Z)C)]`.

Both displayed identities are checked symbolically. Substituting the shifted L into the earlier E formula would destroy this cancellation. The final lower coefficients on K are greater than

`.0737104079`, `.0381972443`, `.1339375866`

on the two high-support angular sectors and the low-support sector. The square-root comparisons are certified by positive rational differences before squaring. Thus R203's entire unbounded-radius estimate checks under its stated R199 moment and arm hypotheses, without a search over spectra.

### The primitive price retained in T209

R190's sharper `.006375K` cost also checks independently. Pad the curvature spectrum to 48 entries. Power means bound the two largest-slot mean by `x/2+.330`; off-diagonal entries of a trace-orthogonal symmetric variation are then paid. Cauchy reduces its diagonal part to the printed one-exceptional-direction estimate. After AM–GM, the remaining quartic dominates `.144−1.853h+6.712h²`, whose discriminant is negative; all coefficients in the difference are positive. The endpoint radical comparisons and `6(.341)(.38)(1/sqrt(15)−1/4)<.006375` pass exact rational/squared checks. This validates the primitive cost retained after the height lift ends, under the available d≤47 bound, without charging the older larger `.00834K` again.

### T209/T210 projection algebra

The support and angular off-slot residuals have nonpositive inner product because `(Σoff alpha)(Σoff alpha³)≥(Σoff alpha²)²`. This determines the sign of the positive-part cross term in the final Cauchy estimate. T210's angular penalties are the expansion of the one negative square `−N(l−X d_x)²`. C is lowered only after fixing this N. Completing that support square and charging the remaining `−Omega d_x²` to the same jet norm is valid. The support dual is an algebraic scalar chosen at each point; no derivative of that dual is taken.

### Historical calculation for T208–210 (superseded)

The original Q32 sources are unchanged. The fixed-point operations use integer outward products and corrected rational-power/square-root seeds. I additionally reran owned copies with undefined-behavior sanitization and an explicit bound before narrowing the reciprocal numerator to signed 64-bit. The mathematical formulas, mesh and acceptance conditions are unchanged, and all first-five-field counts match the original runs. The checked copies and compile logs are retained. A shim containing standard C++ headers was needed because the local Homebrew GCC has an SDK-header mismatch; `/usr/bin/c++` was used with C++20, no fast-math, and `-ffp-contract=off`.

## 3. Rank R202: the missing short shoulder

The actual tent is supported on `.30<x<.38`, `.892<s<.94`. Its radial switch is exactly s=.90, obtained by solving `s−.892=.2(.94−s)`; its angular changes are at `.315,.365`. Its value vanishes at all exterior seams. The undifferentiated change is favorable because `delta<.94²+.254(.94)(.38)−1<0`. This does not establish the derivative signs; the tent's derivative must remain in the verifier.

The two command lists were fetched at pinned commit `base-edition`:

- `R202-low.out`, blob `b69f34b6a13e25d1355086a27e9481ed86ed05b6`, uses **R201.cpp**, 167 ordinary-chart commands.
- `R202.out`, blob `6a4b9e69d9096e84f7a64e302201c510dbb64397`, uses **R202.cpp**, 99 reciprocal-chart commands.

The first covers the tent-free part through s=.87 except its named 11100 row; the second restores that row, supplies `.87–.892`, then covers both tent slopes and all three angular pieces. The coordinate `k=a/z` is reciprocal counting mass, not the fixed knot index. Bounds on the integer physical dimension may be floored after an outward enclosure; fractional virtual multiplicities are not floored.

These programs use conservative **affine binary64** arithmetic, not exact fractions. The compiler's binary64 assertion, disabled contraction and explicit roundoff guards are part of their proof environment. A passing replay is reported at that trust level. It should not be relabeled as the rational Q32 arithmetic used by T208–210. The exact seeds and each complete response are retained as JSONL, permitting an explicit coverage/count comparison.

## 4. Spatial carriers and angular projection

### G243 and R290: one-dimensional differential barriers

The two carrier arrays are genuine lower bounds for the real-angle tube, not direct statements about the actual curvature spectrum. I checked the G214 operator, the positive clearing factors, endpoint convention, C1 join and maximum-principle use. At a negative interior minimum of the difference the positive reaction term contradicts the differential residual. The finite endpoint margins exclude zero and infinity; at the C1 join either one-sided second derivative gives the same conclusion.

The endpoint exponential coefficient must be `.02101`; `.021` is slightly too small. Both G243 and R290 verifiers already use the corrected coefficient. Their rational tensor-Bernstein residual and endpoint checks pass. The Gaussian tube weights used in the barred carrier bound dominate the actual V174 weights separately on both signs, so the carrier has the stated direction.

G244's 99 axis-chord signs also pass. Its price .042 majorizes either integrated option locally, while it omits the dilation and Gauss gains; it does not spend an extra selector allowance. The clipping threshold 2.10 is inactive on its domain because `s max alpha<2.4(.50)^(1/3)<1.92`. The true reset is bounded in the indicated adverse direction.

### R216/R291/R293: the physical field is not differentiated again

The applicable two-coordinate proof is **`R216-h20.md`**, not current `R216.md` (which gives unrelated pressure/radius gates). The observable `1−q/T` under weights `alpha_i²` has mean zero and the stated inverse-support variance. Projecting the resolvent in its weighted metric gives the two-by-two Gram denominator. Its positivity extends to the first actual pole; beyond that pole the clipped physical tube is zero.

The reciprocal-product quadrature underestimates the integral because the needed even derivative is nonnegative. The node and cumulative-weight roundings have the correct monotonic directions for each signed ray. The perspective `E/(1−exp(−E/B))` is increasing and convex in the two nonnegative arguments; the supporting-plane test for `exp(−L)/Q` remains valid when its positive multiplier is rounded down. Separate convexity/concavity then justifies complete parameter-box vertex tests. Pointwise changes of the numerical projection or the alternative K table do not modify the actual spatial or derivative field.

R291 uses the actual k16 lower weights, so its extension of the pressure-independent resolvent argument does not extend R216's old `.15≤b≤.20` numerical result by fiat. R293's four- and eight-node scripts implement those new pressure weights. In the narrow window the raw signs are relative to intercept 1.630; the documented intercept adjustments must be applied before deciding positivity. A negative raw entry there is not itself a failed claimed bound.

The angular coefficient is allocated once: a stronger K replaces a weaker one. In G245 the comparison with the virtual two-node law and the orthogonal fourth-moment defect are consecutive parts of a single resolvent identity; they are not two comparisons against the same physical spectrum.

### Reconstructed G245 and archived G245a

The cited `G245-replay.py` is absent at the pinned tree, confirmed by the parent inventory. I reconstructed it in the owned directory from the explicit G245 formulas and the archived G245a program. The only changes from that skeleton are the five radial integral blocks `1,1.18,1.36,1.55,1.70,1.85`, the final polynomial interval `1.18≤s≤1.85`, and the gain `.08`. Original G245a is preserved unchanged.

The five exact lower integral sums are

`.135858244686`, `.138803080714`, `.136825457567`, `.137019039383`, `.133195137043`.

All exceed `.13319`. Both denominator and numerator signs on each of the two hinge branches pass, with the printed numerator bidegrees `(7,11)` and `(7,10)`. G245a's original `.95≤s≤1.18` program also passes.

Analytically, the enlarged counting mass in G245 is at least the physical count, giving the exact two-node variance `V0=mu(x−c)` and `V0≤V≤V+`. The two-node tube is compared first; the orthogonal resolvent remainder supplies the gain on `V−V0`. The Hermite pressure and hinge remainder supplies the gain on `V+−V`. Since the former coefficient exceeds the latter, adding them yields the single displayed bound at V+, with no duplicated Gauss or angular credit. Positive real node multiplicities suffice throughout. The fractional-power lower bound used in the last polynomial follows from the positive third Taylor remainder of `s^.6` on `s≥1`.

## 5. Replay results

All assigned runs are complete. The retained logs distinguish unchanged original replays, checked runtime copies, independent reconstructions and abandoned optimization diagnostics. The final conclusions use the successful completed runs only; no completion claim is inferred from an old archived output.

| verifier | result | checked scope / count |
|---|---|---|
| T208 original and checked copy | historical | 12 rows, 2,856 visits, max depth 8 |
| T209 original and checked copy | historical | 18 rows, 2,634 visits, max depth 9 |
| T210 original and checked copy | historical | 12 rows, 72,792 visits, max depth 16 |
| G243 carrier | PASS | both endpoint and differential residual tensors |
| R290 carrier | PASS | both endpoint and differential residual tensors |
| G244 | PASS | all 99 interpolation chords |
| G245 reconstructed | PASS | five integral blocks, two hinge branches |
| G245a | PASS | integral and four polynomial branch signs |
| B197 uplift24 | PASS | actual ramp on 2.4–2.5 shoulder |
| B197 uplift25 | PASS | actual ramp/plateau on 2.5–4 shoulder |
| R203 analytic reconstruction | PASS | rational constants and cancellation identities |

The final extended checks are:

| verifier | final result | coverage / least final margin |
|---|---|---|
| R202-low, using R201.cpp | PASS | 167/167 commands; 47,051,601 visits, 12,282,139 positive leaves, 11,243,745 empty leaves, depth 34 |
| R202 reciprocal, using R202.cpp | PASS | 99/99 commands; 12,954,341 visits, 5,280,363 positive leaves, 1,196,857 empty leaves, depth 37 |
| R291 | PASS | 12 rows; 13334 in units of 10^−7 |
| R293 base | PASS | 11 rows; 7851 in units of 10^−7 |
| R293b center | PASS | 6 rows; 15622 in units of 10^−7 |
| R293c narrow | PASS | 8 angular rows, all seven μ intervals; 973 in units of 10^−7 after the prescribed intercept adjustment |
| R293d wide | PASS | 4 rows; 2601 in units of 10^−7 |
| R292K enhancement | PASS | 32 rows; 2128 in units of 10^−7 |
| S98zzu | PASS | four exact BigInt tensor rows, with explicit sign assertions; k16 determinant/t minimum >1.29296592·10^−7 |

Every R202 command's first five output fields matches its archived counterpart exactly. The two command-key sets were independently checked against their full Cartesian seed sets, including the exceptional 11100 row. `R202-coverage.json`, the two JSONL transcripts, `sectors-resumed.log` and `final-verdicts.json` preserve these checks. The serial run was replaced with a three-worker run after preserving 43 completed rows; only the then-uncompleted row was repeated. No output was treated as successful merely because it was interrupted.

`validate-projection-outputs.py` checks all 73 printed angular rows and applies R293c's seven intercept corrections before asserting positivity. The exact final minima are saved in `projection-verdicts.json`. The R291 and R293 base scripts' printed margins are therefore explicitly consumed, not merely assumed to be assertions. Two attempted FLINT speed adaptations were stopped as unneeded optimization diagnostics; neither supplies proof evidence. The original Fraction programs completed and are byte-identical to the frozen sources.

## 6. Remaining boundaries and integration recommendation

This audit closes its named analytic interfaces and all its assigned finite checks. The full k16 contradiction also uses the other readers' derivative/spatial packages, the single global selector, the clipping/mean bounds, and the global contact and dimension/moment reduction. Their exact verification status belongs to those separate reports. R294 remains a conditional assembly, and this report makes no claim of acceptance or verification beyond its assigned scope.

For a publication supplement, preserve the amended T207 field definition, the map from each sector to its precise source version and verifier, and the distinction between exact integer/rational certificates and affine binary64 certificates. Include the reconstructed G245 program as an explicitly derived replacement, not as a recovered original. Keep the source-version corrections for R193 and R216 visible. No change of physical field, pressure knot or accepted claim is authorized by these audit repairs.

### Required high-angle price repair from the companion audit

The early_high reader found a missing factor `(1+s)` in the cleared longitudinal prices of the original B197-dual and B199-dual scripts. The correct term is `(.19 J−s²(1+s))d²`, where `J=28(1+s)−(1/15)/.00288`. Both owned corrected programs pass all 28 exact tests without additional subdivisions; see `replays/earlyhigh/far/B197-dual-corrected.py` and `B199-dual-corrected.py`, with minimum margins greater than `.1728210332` and `.0842357810`. Those corrected copies are required in the final assembly. This is a real certificate-expression repair, not merely a software dependency issue.

The tie16 reader checked that G246 and R292 use the un-cleared denominator `28−(1/15)/(.00288(1+s))` directly, so their successful replays are unaffected. I independently verified G244's fixed `.042` price against that same true denominator: `s²/[28−(1/15)/(.00288(1+s))]<.28` for `0≤s≤2.4`, by the endpoint-positive concave cleared cubic. The additional radial bound and the native price both remain below `.042`.

The early_high reader independently checked the B197 all-dimension geometry cap: on `z≥.65`, `x≤.607+1.24(.80−z)≤.793<.80` for effective n17–48, using R195/R184 inputs. See its `B197-caps-only.out` (40 exact signs, minimum squared margin `.004210839954113164`). Thus Transport T202 is absent on the high-support derivative patches even outside the narrower n≥28 range used here.


## 7. Final consumption checks and assembly corrections

The completed certificates are used only on their stated domains. For G246, the base R293 table has `a/z` inside [.14,.34], μ≤.44 and reciprocal radius in its permitted long or short interval. The center, narrow and wide alternatives are enabled only when the entire box satisfies the respective μ, a/z and reciprocal-radius limits. At a narrow μ cut the smaller intercept remains a valid bound on the next interval. The proof and the checker both replace one angular coefficient by the chosen one; they do not sum them. The independently checked endpoint signs for `∂μ(μK)` justify the directed cap substitutions. The R292K enhancement is used only at x≤.545, z≥.84, .201≤a≤.22039 and 1.45≤s≤1.81; these imply precisely its c', μ and reciprocal-radius aperture. Its addition to `∂μ(μK)` is positive on that window.

The G245 elastic gain in G246 is used only for z≥.84 and 20/21≤s≤1.85. This is contained in the certified G245a/G245 union [.95,1.85]. The .048 and .08 choices occur on the correct sides of s=1.18. The upper two-node variance and lower inverse-moment variance are kept as distinct endpoints of the same interval; no duplicated angular gain occurs.

For both G246 and R292 the native price is evaluated with the upper variance and an enlarged dimension ceiling, which increases the price. Their bounded-parameter price is the consequence of `2v sqrt(G)≤r v²+G/r`, `v≤.04`, with the same negative `.120G` retained. When `r≥1/.120`, the remaining negative coefficient uses a lower G bound. R292's `.07143` is an outward relaxation of `1/14`, so its debit is conservative. The code divides directly by the correct positive longitudinal denominator. G244's .042 bound was independently checked with that same denominator. The B197/B199 cleared-dual repair described in §6 is required, and a direct diff confirms that restoring `(1+s)` is the only change in those two corrected scripts; all 28 displayed signs in each corrected log are positive.

The hostile assembly report `large16-assembly.md` requested six delivery clarifications. They have been implemented in `revision/supplement/large.tex`:

1. Corrected the literal `kappa_i` typo in the regression numerator.
2. Added an immutable source map for the arms, P0 ODE, Ω, shape B, shoulders, hinge and ν table; made the order of field construction explicit. V176 replaces all historical active lifts and is applied exactly once, with its formula displayed.
3. Included the explicit Codazzi/Gauss tensor, its derivative density and weighted integration argument, together with the precise all-rank pointwise .62 certificate location. This replaces the unlocated standalone V93 reference; an integrated estimate alone is not used for local unsigned tests.
4. Named the final pressure-independent block of `T124-125-INVERSE-NORMAL-REGRESSION.md` and displayed its traced inequality.
5. Added the exact actual-contact input `.25083684<b<.25341739` at the V176 invocation; the wider `.25083<b<.25342` remains only an outward arithmetic aperture.
6. Preserved the global and finite hypotheses explicitly in the supplement's conditional proposition.

The final supplement source is six pages in the standalone wrapper using the shared preamble. All internal labels use the `lg-` prefix. Its references to the cap and lower-dimension sections point to existing supplement labels; the main-paper tube reference is Section 7.6. The compiled pages and final source hashes are retained with the replay package.

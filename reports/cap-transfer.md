# Cap 48: exterior transport, pricing and final interfaces

2026-12-17. Private independent audit. This closes the transport/pricing boundary previously left in `angular.md` §7.6, together with `angular-foundations.md` and `cap.md`.

## Verdict

**The required S98zy/S98zza/S98zzb pricing arguments, R187 upper comparison and its extension through .283, R270 moving radial lower bound, and S98zzs final comparison are valid on the precise apertures used in R186–189.** I reconstructed the analytic implications and independently checked the previously unverified scalar prices. The final R186–189 quadratics and inverse-bootstrap rows were already checked in `cap.md`; this report supplies their analytic interfaces rather than merely rerunning those quadratics.

No additional proof gap was found. Together these audit modules establish the conditional implication: **an actual positive T133 contact satisfying the global smooth compact convex/stability and ordered-envelope reductions, with b>.25, has effective n≤48.** This is a bound on that same contact. It is not a padding argument, an exclusion at all pressures, or an independent verification of the global contact-existence and regularity reductions.

All new checks are in `../replays/angular/cap-transfer-polys.py/.json/.log` and `cap-transfer-constants.py/.json/.log`. Sign decisions use exact rational arithmetic; displayed decimal values are illustrative. The latter saves outward-rounded rational enclosures at denominator 10^30, retaining exact fractions for all decisions.

## 1. Source identity and the kernel being differentiated

The relevant early Rank sources are

- `RANK-R156-RECIPROCAL-CONCAVITY-AND-EXTERIOR-REVERSE.md`;
- `RANK-R157-COMPLETED-AMBIENT-MEAN-AND-CUBIC-SPECTRUM.md`;
- `RANK-R158-COMPLETED-INVERSE-AND-MIXED-JACOBI-COVARIANCE.md`.

The similarly numbered long Reflection filenames concern different arguments. Bare `R156.md`, `R157.md`, `R158.md` are absent at the audit commit and were not silently substituted. R187, R238, R241 and their applicable text were fetched from the pinned commit into the owned originals folder. R187.py was inspected; the independent polynomial reconstruction below covers additional supporting signs not printed by that short replay.

Throughout this report define

`G(c,s)=∫₀∞exp[−bt−t²/2−s²I_c(t)]dt`,

`I_c(t)=∫₀ᵗ r/(1+cr)dr`, `A_c(t)=∫₀ᵗ[r/(1+cr)]²dr`, `B_c(t)=∫₀ᵗ[r/(1+cr)]³dr`,

`g_c(q)=G(c,√q)`, `F_c(q)=∂c g_c(q)=q∫A_c e^(−bt−t²/2−qI_c)dt`,

`D(c)=g_c(1−bc)`, `f1=F_a(1)`, `ν=F_a′(1)/f1`.

In particular F includes the factor q. The older R156 notation F(s) omitted that factor; its value at s=1 agrees, but derivatives cannot be interchanged without this conversion. All differentiations here have Gaussian polynomial majorants and vanishing endpoint terms.

## 2. Pointwise kernel tangent and the large-curvature tail

For q=s²≤9, c↦G(c,s) is increasing and concave. Indeed

`G_cc=q∫(qA_c²−2B_c)e^(−V)dt`, `V′≥(1+q)t/(1+ct)`.

Integration by parts gives `(1+q)∫A_c²e^(−V)≤∫(A_c²/p)′e^(−V)`, p=t/(1+ct). The scalar inequality `(A_c²/p)′≤(20/9)B_c` follows by expansion in z=cp: the coefficients at 0,1 vanish; those at 2–5 are exactly

`1/180, 1/70, 17/700, 163/4725`;

all later coefficients are visibly nonnegative. Hence `20q≤18(1+q)` suffices, exactly q≤9. This verifies the curvature tangent on s≤3 without a pressure restriction.

The exterior normal Jacobian and concavity of `−I_c(t)` in c give `D(x)≤EG(θ,s)`, θ=tr(A³)/q. Thus on s≤3 the tangent at a applies. On s>3 the following direct bounds suffice:

`G(θ,s)≤G(s,s)≤2/s−b/s²`,

`G(a,s)≥G(0,s)≥1.188/s−b/s²`,

`F_a(q)≤2q/[3(1+q)²]`.

The first estimate uses b/s<√2, valid on the whole cap aperture. Consequently the tangent error is at most `.812/s+2a/(3s²)`. For a≤.164 this is less than `.018(s−1)²(s+1)` on s≥3; checking the endpoint s=3 suffices by monotonicity. No pointwise curvature ceiling is assumed.

## 3. Global tangent for the angular derivative and its signed use

With u=I_a(t),

`F_a(q)=q∫₀∞u e^(−(1+q)u)w(u)du`,

`w=e^(−bt−t²/2+I_a)A_a/[p_a I_a]`.

The ratio A/(pI) is the mean of z under density proportional to `z/(1−vz)²`, v=at/(1+at), and increases from 2/3. Its logarithmic t derivative is at most a/(1+at): the covariance derivative is bounded by `2(1−Ez)/(1−v)` and Ez≥2/3. Combining with the exponential derivative proves w decreases and `0<w≤2/3` when a≤b. For `γ=−u w′/w`,

`0≤γ≤b(√(u/2)+au)+a(√2 u^(3/2)+au²)`.

Under the normalized u^m gamma tilt, integration by parts gives `(1+q)E_m u=m+1−E_mγ`. Thus F is concave for q≤2, and F′<0 for q≥2 whenever the displayed gamma bound is below 1−1/q. At q=1, `ν=E_1γ/2≥0`. The q=1 and q≥2 bounds checked here are:

| application | a upper | b upper | E₁γ at q=1 upper | E₁γ for q≥2 upper |
|---|---:|---:|---:|---:|
| R186, a harmless enclosing box | .155 | .262 | .508351 | .325476 |
| R187 extended / R189 | .164 | .283 | .547373 | .350795 |
| S98zzs final comparison | .150 | .278 | .509480 | .329347 |

They imply respectively ν<.26, ν<.275, ν<.255 and the global upper tangent `F(q)≤f1[1+ν(q−1)]` for every q≥0. The first enclosing box is slightly weaker than R186's separate rows but still proves the required .26 bound.

The tangent must not be multiplied directly by θ−a, whose sign is unknown. S98zy uses `θF(q)−aF(q)`, multiplying the upper tangent only by θ≥0 and paying the deficit of the second term. R187 instead transports `g−aF` as one positive measure; that argument is verified in §5.

For the signed cancellation, the exact identities already established in `angular-foundations.md` give

`j1=J(θ,1)=EΓ:(A−aΠ)−bT+Eθ(1−p)+aΛ`,

`Eθ(1−p)≤b²√(Lj)/2`.

Substitution into the linear tangent price yields

`Ψ≤νT+(1−ν)/(1−B)[√(V_Az)+(b/2)√(Lj)]−(1−νB)BL/(1−B)`.

This proves the ordinary signed price in S98zy/S98zzb, retaining the favorable BL term. For R188/R189 the separately proved S98zzx diamond instead gives the coefficients 4/3, 1/4 and `−(T−BL)/3`. The two positive forms underlying that diamond are the same forms used in V117; no independent covariance allowance is added.

## 4. Gaussian radius change and the reverse derivative

For b/2≤c≤b put w=√(2I_c), J=dt/dw. The ODE `J=w/t+cw` gives `t≥w+cw²/3` and `J≤exp(2cw/3)`. Hence

`e^(−bt−t²/2)dt≤e^(−ζw²)dw`,

with ζ=.64 for b≥.20 and ζ=.675 for b≥.25. Indeed the additional exponent is at least

`[2√((b−2c/3)c/3)+bc/3]w²`.

Its minimum over c∈[b/2,b] is `2b/3+b²/6`, equal to .14 at b=.20 and greater than .175 at b=.25. Also `A_c≤w³/3`, `B_c≤w⁴/4`.

It follows that g's q-tangent remainder is bounded by that of `√(π/2)/√(2ζ+q)`. The F deficit is bounded using `−F″(q)≤8/[3(2ζ+q)³]`. Independent directed checks give:

| 2ζ | g remainder, s≤.5 | g remainder, s≥.5 | g remainder, s≥3 | F remainder |
|---|---:|---:|---:|---:|
| 1.28 | <.132 | <.138 | <.069 | <.252 |
| 1.35 | <.121 | <.127 | <.064 | <.227 |

Each remainder is divided by `(s−1)²(s+1)`, with the continuous value at s=1. Also `−g′(1)<.183,.174` respectively. The h prices used by the cap follow from `.138+.15(.252)<.176`, `.127+.155(.227)<.163`; the separate large-s tail is absorbed by the stated difference of g remainder bounds.

The lower derivative comparison is independent of that upper tangent. Jensen gives

`f1≥ exp[−1.33P+3.323A/(3(1+.75A·6/3.323))]/[6(1+.75A·1.33)²]`

at the upper parameter bounds a≤A, b≤P. It is decreasing in both variables. The underlying probability is proportional to t³e^(−t²); its first, third, fourth moments justify the rational constants 1.33,3.323,6, and the reciprocal estimate is made under the third-moment bias.

On a≤c≤x≤b the radial lower price is

`−g_c′(1−bc)≥(√π/8)e^(−2P/√π)/(1+4P/(3√π))`.

The angular curvature has lower bound

`F_c,c(1)≥(15√π/144)e^(−1.806P)/(1+.75·1.806P)^4−3√π/[16(ζ+.5)^(5/2)]`.

The positive term is Jensen under t⁶e^(−t²); the negative term uses the transported B_c bound. As `F_c(1−bc)≥(1−b²)F_c(1)`, integration proves

`[D(x)−D(a)]/b≥δ[(1−b²)f1+b(β−ρδ)]`,

whenever the preceding radial price exceeds β and half the curvature exceeds −ρ. This is the lower comparison used in S98zza/zzb and R186/R188. R189 replaces only β by R270's stronger moving value.

The directed script checks every cap row, not just an illustrative box. In particular S98zzs has `f1>.10003122295`, radial price `>.13389973333`, half curvature `>−.10419058648`, sufficient for its `.099/.133/.105` final substitutions. R186–189 have all their stated f*, β and ρ inequalities. The narrowest R189 f1 bound is `.10207890278…>.102` in its first row.

## 5. R187's single transported tangent

At fixed w, let r=aw, T=t/w, J=1/T+r. Differentiating the transformed integral in a gives

`(g−aF)(q)=∫e^(−qw²/2)e^(−bt−t²/2)J[1/T²+w(b+t)(J−T)]dw`.

The identities `rT′=J−T`, `J−rJ′=J/T²` prove this formula. Since J≥T, its measure is positive; its q-tangent remainder is nonnegative. This is the point where separate estimates of g and F would lose the needed saving.

The lower ODE comparison

`T≥T0=1+r/3+r²/(36+6r)`

has residual exactly `2r³/[(r+6)²(r²+6r+12)]≥0`. Writing the transported density after removal of `e^(−bw−w²/2)` as `e^(−X)(Y+KX)`, the source's bounds follow:

`Y≤1−.07r²` on [0,.41],

`K≤1+mr`, with m=1,1.009,1.05,2 on the successive stated ranges.

I independently checked the K polynomials, their endpoint monotonicity, the Y polynomial, and the middle rectangle in (w,a). The first two relevant Bernstein minima are `96.8369027195…` and `.009549991817…`. For w≤1.75 the logarithmic bound follows from `(1+r)log(1+r)−r≤r²/2`; for w≥2.5 the quadratic lower Taylor bound for e^X suffices. This proves the density bound `≤e^(−.204w−w²/2)` for a≤.164 and b≥.22.

Integrating the degree-four upper Taylor polynomial for e^(−.204w) against the nonnegative q-tangent kernel reduces the remainder to the rationally parameterized degree-14 polynomial in R187. I rebuilt it directly from the five reciprocal-power tangent remainders, preserving the exact negative even-power terms. Its three interval minima on `[0,.25]`, `[.25,.5]`, `[.5,1]` are respectively greater than

`.0039713`, `.0024373`, `.36275`.

Thus the `.1325` remainder holds globally. On the separate s>3 curvature-tail treatment the alternative cost `.069+.252(.164)+.018=.128328` is smaller, so the same bound remains valid.

Finally F_c′(1)≥0 implies `−g_a′(1)≤−g_0′(1)<.1738`; the degree-six global exponential upper polynomial gives `.17378701880` as an upper enclosure. Since g_a″ decreases in q,

`g_a(1−B)≥g_a(1)−B g_a′(1)+β2 B²`.

Jensen at the t⁴e^(−t²) mean gives `g_a″(1)/2>.04683354234` even at a=.164,b=.283. Therefore β2=.046 and the whole R187 comparison extend through .283:

`[D(x)−D(a)]/b≤f1Ψ+b(.1738L+.1325h)−.046 B²/b`.

There is no unexamined extrapolation from .281: the density comparison uses only b≥.22, while the upper b endpoint occurs solely in the gamma and Jensen lower checks explicitly repeated at .283.

## 6. R270's moving radial derivative

Let `Gmov(c)=−g_c′(1−bc)` and `M=∫I_c²e^(−bt−t²/2−(1−bc)I_c)dt`. Direct differentiation gives

`Gmov′(c)=bM−F_c′(1−bc)`.

The ratio A/(Ip) is increasing by the same likelihood-ratio argument as in §3. Thus `(IA/p)′≥2A`. Integration by parts, with `L′/p=2+b/t+ct`, gives

`F_c′(1−bc)≤∫IA[b/(2t)+ct/2+bc]e^(−L)dt`.

This compares the loss to bM **inside the same integral**. The inequalities

`t/w≥1+r/3`, `t/w≤(1+r/6)²`,

`A≤w³(1+r/6)/[3(1+2r/3)]`

and the two rational inequalities in R270 are valid for every r≥0. The latter differences factor respectively as

`r²(8r+21)/[6(r+3)(2r+3)]`, `3r³/[8(2r+3)]`.

Under the normalized I² measure the relevant increasing functions are dominated by the w⁴e^(−dw²) law, using d=1 on [0,b] and d=1.113 on [b/2,b]. Its unnormalized likelihood ratio starts at one, which separately gives the mass upper bound. The polynomial `w²(1−cw/6+7c²w²/36)` is increasing; its cubic/quartic moment correction under the comparison law is nonpositive for c≤.283. The normalized comparison cannot be replaced merely by a mass bound.

The independently enclosed constants are

`α_1<.998913<1`, `α_1.113<.905677<.91`, `M<.127148<.128`;

`M>.09561229945>.094` for c≤b/2, and `M>.08985416367>.089` for c≤.74b.

The lower M values follow by Jensen under t⁴e^(−t²), with the logarithmic prefactor and exponent both convex; its dependence on c is decreasing throughout the stated box. The positive slope sector ends at `(2/3)/.91<.74`, so these constants cover exactly the places they are used. Integrating the signed lower envelope in z=c/b gives

`[Gmov(c)−Gmov(0)]/b²≥295847/16800000=.01760994047…>.01760>.017`

for c∈[b/2,b]. This does not assume Gmov itself is monotone.

For the three cap strips, degree-nine global Taylor lower polynomials for e^(−Pt), integrated against t²e^(−t²), then the `.017b0²` gain give

| (b0,P) | Gmov lower bound | price used by R189 |
|---|---:|---:|
| (.25083,.254) | .168613060098… | .168 |
| (.25910,.262) | .167254568360… | .167 |
| (.267,.283) | .163639345096… | .163 |

The corresponding R270 printed `.16861/.16725/.16363` bounds are also all certified. The older R241 curvature refinement is not needed here; R270 supplies only the radial replacement, exactly as R189 states.

## 7. Interface with the final cap and S98zzs

The basic dimension bound in `cap.md` gives n≤62 when b>.25. The same report's ordered-knot argument gives k≤16. The strict lower pressures for k≤12 exceed the pressure allowed in dimensions n≥49. Hence the exhaustive cases are:

| effective dimension | available knots | closure |
|---|---|---|
| n=51–62 | 16,15,14 | R186; its last row uses S98zzs with the corrected n≥51 trace |
| n=50 | 16,15,14, and any permitted part of 13 | R188 |
| n=49 | 16,15,14,13 | R189 |

R186's `.267≤b≤.278` last row contains the whole available range; it does not extend the k=14 chord beyond the dimension bound. R188's last enclosure ends at .281 and R189's at .283, covering their entire respective dimension apertures. Pressure endpoints and non-contact gaps between chords are handled by the ordered-knot reduction, not interpolation.

For S98zzs's last-range use, the previously checked inverse bootstrap gives L<.17, T<.132, V_A<.094, a<.15, μ<.39 and the quoted m bound. The already proved radial identities give H_*<.327 and h<.355. The G170 pair `(2,1.611)` and two-center ground argument give j<.57. The reverse kernel constants are verified in §4. The forward coefficient is below .14 by the two displayed root bounds, while δ>.351. Thus its final scalar inequality is exactly the independently checked contradiction in `cap.md`; no old pressure-specific theorem is required.

For R186–189, let `r=√(J(s,s)/(b²T))` when T>0. This is the **radial Jacobi parameter**, not the older residual parameter `√((T−k)/T)`. Therefore λ only needs to exceed √l in these final formulas. The earlier inverse-bootstrap formulas retain their own residual parameter and denominator 1−B. The source switch is legitimate and must be preserved in exposition.

The two-square cancellation is proved from the same angular inequality. For multiplier ω, put `t_ω=3.2t/ω`; Young costs `V_A/(2ωt_ω)` and `ωt_ω z/2`, then the second cost cancels the negative z term from the centered j bound. Thus the additive term stays `V_A/(6.4t)` for both R189 pairs. Using distinct valid pairs in two separately necessary comparisons does not spend one variance budget twice.

In R188/R189, retaining `−BL/2` in the angular-gradient estimate is valid. The combined coefficient of ℓ=L/T remains positive even for the larger `(9,5.562)` pair: `.735P>5.562b0²/4` in all three rows. Hence replacing ℓ by its upper l has the stated direction. The `.735` angular-center bound uses d=49 or d=48 respectively; both satisfy the necessary Hölder bound. R186 uses the separately verified m³a lower center, so it imposes no d≤50 restriction on n≥51.

The signed diamond's negative `−(T−BL)/3` term uses the lower reciprocal denominator, while only the positive paired price uses `1/(1−B_+)`. Since B_+l<1, this sign is correct. The retained BL term saves at least `.012bL`, as `f1 b/2>.012`; R187's intercept saves at least `.046b0³/4`. They therefore change `.1738L` to `.1618L`, with no second subtraction of the same term.

I additionally checked the post-bootstrap moment apertures (m,μ) in all k15/last rows using the displayed Q floor, radial variance inequality and elementary cubic moment bound. They satisfy every final table entry, including m>.952 and μ<.380 in R189's last row. For k16, the earlier angular audit provides the common `.936/.373` bounds.

Multiplication by the positive quadratic C and introduction of `u=CT/V∈[0,1]` retain the T=0 intercept. At T=0 the inverse bound forces L=0 and the radial J energy vanishes, so setting r=0 is legitimate. The separately affine (u,ν) corner tests and positivity of D, already independently reproduced in `cap.md`, justify the final f1→f* substitution. The quadratic checks over all real r are stronger than the required nonnegative geometric range.

## 8. Status and reproducibility

All new analytic and scalar checks above completed. The new polynomial and directed-constant certificates pass; no numerical sampling of hypersurfaces or dimensions is involved. The only implementation recovery was shortening saved fraction strings by outward rational rounding after Python's string-length limit; proof decisions remained exact.

This report removes the prior local transport/pricing qualification on the cap. Remaining conditions are the global actual-contact/regularity/envelope assumptions explicitly stated in the other audit modules. Combining `cap.md`, `angular.md`, `angular-foundations.md` and this report gives an independently reconstructed cap-48 chain under those assumptions. It makes no claim of formal verification, outside acceptance, equality classification or historical priority.

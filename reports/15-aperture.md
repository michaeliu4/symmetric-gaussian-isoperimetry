# Independent k15 aperture audit: R296–299 and R302–303

Date: 2026-12-17. Frozen source: `base-edition`, `src/`. Owned replays are in `../replays/mid13/`. This supplements `tie15.md` and deliberately does not repeat the inverse/Gram and R296 four-clock proofs already established in `inverse.md`.

## Verdict and exact scope

**The six assigned aperture chains pass under the common T133 smooth compact convex essential-core and stability hypotheses, with the corrected inverse-coordinate interpretation in inverse.md.** No new mathematical gap or negative scalar control was found. All additional arithmetic was reconstructed independently using exact rationals and outward rational radicals; all scripts listed below passed. The only script-edit failure during this work was an unmatched parenthesis in the newly written polys15.py, corrected before its mathematical checks ran.

| Result | Actual tangent d | Effective n | Verified output |
|---|---:|---:|---|
| R296–R297 | 20–24 | 21–25 | Translated-square aperture, curvature/bootstrap estimates, normal/position/reciprocal and odd-frame inputs |
| R298–R299 | 25–28 | 26–29 | Improved Cayley variance and across-floor pairing, all pressure branches, aperture and common feedback |
| R302 | 29–47 | 30–48 | L/T<.857 and L<.728D_* from one conditional regression/reflection argument |
| R303 | 29–47 | 30–48 | Broad improved curvature/normal inputs and L≥.32T ⇒ R>.380Λ |
| R303 §3 | 29–33 | 30–34 | Sharper moving-frame aperture and odd-position projection bounds |

These are necessary conditions at the 15/16 strict maximizing contact. They do not by themselves exclude a contact or apply to arbitrary fixed-dimensional stable minimizers. The subsequent fields and sector certificates remain in tie15.md. In this notation L=Λ/b² is a global dilation defect; it is not the pointwise radial L of the final moving-frame certificates. R296/R298 use B=b/a and δ=ab; R302/R303 instead use B=ab.

Shared inputs already independently owned elsewhere are used explicitly: `inverse.md` for corrected R193/R245, normal trace, and original R296 clocks; `shape.md` for S98zzy/R271's pressure-independent pointwise angular inequality; MidLow for T215–218's moving-rank roofs and actual-K slot geometry. The k15 shape surcharge .075, rather than R271's older pressure-specific .051, is independently checked here.

## R296: the translated-square bootstrap is not circular

The mean floor for U=\widetilde A/a follows from gF≥b(I+2N), N≥F²/1.018, and \widetilde A/a=F/a−(B−1)N. The coefficient of N in this substitution is positive on every row. It does not require simultaneous diagonalization. The Cayley derivative uses the corrected intrinsic trace `abS+dΛ`, not a rank-specialized replacement for dΛ. The general hinge identity and the dimensional correction in S98zzzc supply the stated variance U+Vl.

R285's scalar covariance proof applies at the actual damping α=.972a; only the rational damping, not pressure or ε=a², is rescaled. All required α intervals fit. The .328 unshifted covariance uses two elementary arms, with maximum .32768 on the upper arm. The .60 and .72 shifted controls were independently expanded on their full intervals, with transformed-coefficient minima .215664 and .06243458.

All 17 translated-square rows were reconstructed, including both reciprocal-clock endpoints. Their minimum margins by step are .03316575, .02085766, .00106028, .00250993. The step-3 and step-4 hinge margins have minima .00542529 and .00209796. The hinge lower line is decreasing in l after subtracting its positive h²l term: the exact check includes 1.2z>h²; thus replacing l by l0 is justified, rather than a sampled endpoint guess.

Only the first two columns are used initially. They give a<.240 and enough aperture to bootstrap the tilted curvature. Independent bounds are T<.319187666<.323, angular energy/T<7.476892017<7.48, and μ<.393908103<.395. The improved angular price j=.320 then gives T<.267897091<.269, M0>.47bI, and Z<M0. The trace/width argument already checked in inverse.md is therefore available before columns 3–4 ask for u>1.12. Those later assumed a intervals imply p>.25. This closes the dependency order without a width/spectral circle.

The final S and D ceilings were independently checked at all five a endpoints. No positive lower threshold on S is inserted globally: only a row assumed for contradiction uses its own positive S lower endpoint.

## R298: variance, pairing, and all branch joins

The new variance argument is valid for the averaged scalar spectral law in each eigenvector of Eη(U). These laws have mean at least c and c lies in [.48,.61]. For a nonpositive Cayley mean, the size-biased Jensen estimate gives the stated square bound. Its endpoint factors are nonnegative because 1−c−c²>0 and (1−c)(1+c)²>1 throughout that interval. For a positive mean, ordinary Jensen gives the stated lower second moment. The remaining quartic has full-interval transformed-coefficient minimum .2125. Thus the pointwise bound V≤5.30W0+KS is valid even though U and Eη(U) need not commute.

Completing `−εV²/5.30−2(p−1)V` gives the extra 5.30(p−1)²/ε term exactly. The intrinsic derivative has the corrected dΛ contribution. The ambient derivative comparison follows from the identity

`(1+y)²−4(1−α)y(1+αy)=[1−(1−2α)y]²≥0`.

Consequently its cost is the same W(.972), moved once to the left of the resulting lower line; it is not charged as an independent reserve.

The across-floor mixture argument is also valid: pair deficit mass below c with the needed surplus above c, leaving only nonnegative singleton costs above c. Variance is concave under mixing, so the pairwise covariance bound gives the full law's bound. At fixed (1+y)(1+z), the required positive quotient decreases with y+z. The two arms y=z≤.61 and y=.61≤z therefore suffice. Exact full-arm polynomial minima are 5.92423716 and .145479829; beyond z=4.1 the numerator bracket is negative.

All eight preliminary aperture tests pass, minimum .029216746. All final rows were checked for all three l regimes and, at d=27,28, **both** pressure branches at b=.2615. The same b=.2615 boundary belongs to both closed enclosures. The lower-branch reference ceiling .2569 was independently obtained from V217's pressure parabola. The g ceilings 2.070/2.080/2.101 are independently justified by l≤.55, l≤1, or the unconditional clock, respectively. The low-l auxiliary width proof uses the already checked first-coordinate inverse tangent and its enlarged quartic, then the independent .85 width evaluation; it gives p>.18 on each assumed a interval. All final hinge contradictions pass with margin >.0144. The final a and da² ceilings pass at all four dimensions.

The logdet identity used for the intrinsic derivative has a legitimate smooth-core domain. The least principal curvature is a nonnegative viscosity supersolution of the intrinsic Simons inequality; it is positive at a farthest pole by the Hessian of |Y|²/2. The strong minimum principle on the connected compact convex boundary gives A>0 tangentially, so logdet A is smooth. This uses the geometric part of S98zg, not its pressure≤.1 numerical conclusions.

## R297/R299: feedback and consequences

The simultaneous trace inequalities are combined with their actual positive coefficients before maximizing the resulting convex quadratic in a. All G(a) endpoint calculations, E(v)>G thresholds, and both Schur endpoint costs were independently reconstructed. The F-root and v/f(v) are increasing on the relevant N<.5 interval. The Schur scalar function has at most one interior minimum, hence the maximum is genuinely at an endpoint.

For R297, the final per-d Γ ceilings are .011819606, .013397472, .014913066, .016207825, .017553598. For R299 they are .019078881, .020126748, .021135766, .022087019. Every table bound is outward. The actual final R299 normal-threshold gap is at least .000159534.

R299's expanded clock was replayed independently from the original script; its four exact minima are .000247224966, .000378609, .00030796, .000761488549. Its successive curvature ceilings are .407410083, .353837910, .314882665. The two angular-center updates give .388977679<.390 and .369988249<.371. The .47 mean-curvature floor is improved **after** T<.315 is proved and before that floor is used for the next curvature endpoint; there is no circular inference.

The moving-frame matrix floors/caps, covariance bounds, relative-pressure bounds, reciprocal multipliers, directional width series, and spectral projection losses were independently substituted. In particular the projection-loss values are .006116651<.00612 for R297, .008198541<.00820 for R299, and .008086628<.0081 for R303. The underlying odd-gap theorem remains the shared spectral audit's premise; no padded dimension replaces the actual drift dimension.

## R302/R303: distinct regression budget and one centered reflection

R302's initial ten-step G254 bootstrap was reconstructed on the single interval [.53,.82] using the general rank cap .300. It ends at g=.4669, L=.6072, μ=.5245, j=.3365, T=.4196, c=1.1629. This is independent of T217's earlier contradiction hypothesis and of G254's optional f-mean test.

Under L/T≥.857, the complementary inverse controls r=R/Λ before improving the operator aperture. The four feedback steps retain **G_c for Γ=R+Λ and R_c for the Schur costs**. Their final outputs are r<.392066734<.393, C0<.704287125<.705, C1<.721821041<.73. Treating R+Λ as R would lose these bounds; the source does not do so.

The relative gamma-tail argument was independently checked at ε0=1.30/(28−.687), k=14, A0=1.74, J=3.04. Its exact rational upper sums are .001927532279, .000592984365, .000267857667. They fit all three displayed constants. The bound scales with εEℓ and therefore remains valid as the nonround defect tends to zero. The continuation of the gamma test is Lipschitz and uses first-order integration by parts; the cubic positive-part tail is admissible.

The joint affine/angular reflection uses one centered augmented form. Its ellipsoid inequalities keep the same nonsymmetric C0 in both columns. The two radicals eliminate Z0 by Cauchy; after the fixed Young weight .093, the result is affine on 0≤X≤Γ_ang≤τ_N D. Checking the three vertices is therefore exhaustive. The R247 cap Sym(NF⁻¹)≤.86 was independently checked at its worse original b,m,c values; the improved current Gram data preserve it. The covariance cap 1.018 follows directly from the position/normal Gram square and does not require citing R303 circularly inside R302.

For R302 the pure/mixed tails are .009153669 and .000138123; the reflection cost is .134656592, yielding **r>.397810906**, contrary to r<.393. For R303's conditional lower-price argument the corresponding figures yield **r>.384810786**, contrary to r≤.380. The full q2 quadratic has positive leading coefficient and negative discriminant. No spectral field changes, extra variance copy, absolute defect threshold or unverified continuum grid enters either contradiction.

R303's unconditional broad and narrow feedback tables were reconstructed separately, retaining R_* rather than G_* in both Schur errors. The final broad ceilings are Γ<.024465725, R<.018444599; narrow ceilings are Γ<.024130700, R<.018196442, with E(v)−G_*≥.0000733424. The narrow inputs and all derived reciprocal/normal/position constants pass. The extra implication R>.380Λ is not used to prove the narrow table. The μ<.340 input is G256's elementary angular-center calculation, independently checked here; G256's optional support majorant is not used.

## R195 bridge into T217/T218

Only R195 §§1–2 are transported. R161's augmented Jacobi identity is explicitly pressure-independent, and the current constants use 1.6725, .214 and the actual μ ceiling. With the actual-K quantities C2,Co,Ct furnished by T216, the definitions give the **exact cancellations**

`1.915 J1 = lambda−U0`, `2U0+lambda/(4 alpha)=3.2 J1`.

The remaining radial square has positive coefficient Xc. Direct exact substitutions give:

| consumer | lambda | Xc | lambda alpha/1.90 | PL |
|---|---:|---:|---:|---:|
| T217 | 7.431153957 | 1.671110841 | 1.018892883 | 6.111857636 |
| T218 | 6.926997653 | 1.858857351 | .981024258 | 4.940509984 |

Both fit the source choices. MidLow independently supplied clarified actual-K costs, avoiding unlisted .66/.69 tilt-product claims: common (1−t)k≤.71 and Cii<.81/.73 yield C2<3.900373/3.643924 and Ct<.365088/.355725. These are stronger than the C2=4.05/3.78 and Ct=.42/.36 used above; Co is unchanged. This report does not import R195's unrelated k16 numerical rank roof.

## Evidence and remaining division of responsibility

Successful scripts/logs in `replays/mid13/`: `aperture15.py`, `feedback15.py`, `bootstrap15.py`, `reflection15.py`, `polys15.py`, `R299-k15-clock.py`. The first five were written independently from the proof formulas. `15-APERTURE-MANIFEST.json` pins their hashes. All rational radical enclosures use integer square-root bounds; the ten-step coarse bootstrap uses outward exact 1e-4 rounding as explicitly stated.

The present report closes the six named k15 aperture lemmas and the R195 bridge. V217's standalone n16–20 aperture is assigned to MidLow; its pressure-specific conclusions were not assumed as conclusions for higher dimensions. Only its universal identities were re-specialized above. Contact construction, global regularity/convexity/attainment, the shared inverse and spectral lemmas, and the final sector certificates retain their separate ownership. No accepted claim, publication status or global theorem state was changed.

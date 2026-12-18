# Large-rank 16/17 spatial packages G213–242 — independent audit

17 December 2026. **Analytic status:** the shared angular projection, exact radial ODE, differentiated barriers, reset correction, support/mean reductions, and same-budget joins reconstructed below are sound. No substantive mathematical failure found in this pass. One omitted justification in G229's .000428 square is supplied in §7.

**Numerical status: complete.** All 36 serial replay jobs in `replays/spectral/spatial/jobs.json` finished successfully, including all three G242 arms. The final `validate.py` pass verified 43 source/replay hashes, every requested job and successful exit, the exact angular receipt floors, printed-only guards, and the G241/G242 row counts and positive controls. `validation.json` has **no remaining indices**, and `running.json` records completion. The total serial certificate time was 2,874.122 seconds. The supplemental exact identities and short scalar checks also passed in `local-checks.out`.

**Verdict within scope.** G213–242's mathematical reductions and finite signs close the x≤.38, s≤2.40 spatial column of R294, conditional on the common physical trial and the separately assigned contact, chord, moment-roof and global-mean premises listed below. No missing or failed assigned certificate remains. This is not by itself an end-to-end proof of R294 or of the target theorem.

## 1. Scope, ownership and common physical input

This report concerns R294's spatial region

    .14≤x=tr(α³)≤.38,  0<s=|A|≤2.40,
    .25083≤b≤.25342,  .5≤y=a/b≤.98614,

at an actual T133 16/17 maximizing contact, with the stated R184/R184a/R195 rank roofs and global mean m=Ef≤.515. The eventual application has effective n=28–48 and actual tangent d=n−1≤47. The lower x endpoint is safe since x≥1/sqrt(d)> .14. Some component estimates are proved on larger slot ranges up to64; that is a relaxation, not a change in the physical dimension.

Coordinated with the other auditors:

- full_cap owns G243–246, R290–293 and R294's integrated carrier/regression ledger;
- tie16 owns the lower-rank central/exceptional packages, selector/mean results and G246/R292 replays;
- mid_high/tie14 own the derivative packages;
- early_high owns x≥.50 and the far-radius B199/B197/B194/B193/B190 comparisons.

No overlapping spatial replay was requested from these lanes. This report supplies G213–242, not their external mean, moment, derivative or integrated-selector premises.

The physical field is kept fixed: T175 arms and literal support blend, support origin .25, moving angular shoulder starting at **.25820**, V174's actual offsets, V176's matched lift where active, and the G222 reset about **S_x**, where S_x²+bxS_x=1. The angular and longitudinal variables differ: only the latter uses χ=proj_[.25,1/sqrt15] x. The scalar-neutral T176 skew and T201 height decrement are not additional scalar credits. A nonnegative height decrement preserving `h²/(1−bsx)+sP` weakens the angular pressure debit and therefore preserves the spatial lower bounds.

There is no clipped-curvature debit in this column: convexity gives nonnegative α_i, `Σα_i²=1`, and `max α_i≤x^(1/3)`, so `max κ_i≤2.40(.38)^(1/3)<2.10`. Also `1−bsx≥1−(.25342)(2.40)(.38)>0` throughout the column. The reciprocal comparisons below therefore use their stated positive denominators.

Both selector prices are checked separately, with the **single** .04675G reserve. There is no pointwise selection of whichever integrated selector is cheaper and no second .012G or .03475G credit. These are spatial implications; no derivative conclusion is inferred from matching field values at a seam.

## 2. Exact source and execution record

The snapshot is `base-edition`. Copies and SHA-256 hashes are in `source-manifest.json`. Missing original G220/G229 carrier arrays and G225–227 files were fetched at that pinned commit and saved in this owned folder.

Two source collisions matter:

- the angular two-moment projection is **R204-h20.md**, not the later derivative `R204.md`;
- the radial ODE source is **R176-TWO-ANCHORED-OUTER-RADIAL-BARRIERS.md**, not the later covariance `R176.md`.

The actual reset replay is `G222-214.py`, including both **.02101** in the endpoint exponential bound and **.0482** in the left reset. `G222-218.py` and `G222-219.py` replace the anchored right reset by the true x-dependent one. Replaying only G214/G218/G219's older anchored scripts would not close R294.

The jobs use one serial process and set BLAS/OpenMP/Accelerate threads to one. Every output is saved separately. The runner resumes completed successful jobs rather than repeating them. The only changes in copied certificate scripts are additional **unrestricted-integer magnitude checks before conversion to int64** in G223-family/G234 scripts; their originals check magnitude after the cast. Formulas, constants, partitions, and sign tests are unchanged. This makes the overflow premise explicit before it can be used.

`run.py` is the resumable driver. Do not start a second instance while the PID in `running.json` remains active. After completion run `python3 validate.py`; it checks every completed return code, exact angular receipt rows against the required floors, printed-only G232/G240 guards, row counts, and the negative endpoint receipts used by G235. Failed or pending rows remain visible, not silently skipped.

## 3. Shared angular projection: a finite moment argument

Under the weights α_i², T=α_i has mean x and variance V. For V>0 define

    r=E[T(T−x)²]/V.

Weighted Cauchy gives `0≤V≤min(xr,(P−x)(P−r))`. For the cubic hinge g, L(t)=g(t)/t is convex with nondecreasing second derivative up to every relevant slot cap. Consequently its secant j(t)=(L(t)−L(x))/(t−x) is increasing and convex, and

    J_g/V≤j_X(0)+[j_X(P)−j_X(0)]r/P.

This is a chord under the **same variance weights** defining r. The improved slot caps need only bound the actual slots and satisfy P>X; they do not need the older coarse condition P≥X^(1/3). They follow here from the remaining-slot Cauchy lower bound on x. In G240, the actual d≤47 gives the sharper denominator sqrt46; earlier G213-family bounds deliberately use the weaker .125 coefficient.

Before the first focal point, project `(1+tT)^−1` on span(1,(T−x)/sqrt V) in the positive weighted inner product with weight1+tT. The 2×2 Gram matrix is `I+t[[x,sqrt V],[sqrt V,r]]`. Its eigenvalues lie in the slot interval by compression. This proves the reciprocal Jensen-gap lower bound, hence after integrating the logarithmic derivative of the tube product,

    log(P_x(±y)/P_α(±y))
      ≥(Vy⁴/4)∫_0^1 4v³/D(±vy) dv,
    D(t)=(1+tx)[(1+tx)(1+tr)−Vt²]_+.

At or beyond the actual first pole, the true product is zero, so the same lower comparison is automatic. The retained inward range has xy≤.96; a spurious second positive component of the clipped determinant cannot enter before the reference pole.

The reciprocal has nonnegative fourth derivative before its pole. Cubic Hermite interpolation for the two-node quadrature of 4v³dv gives a lower bound. The directed nodes/weights used in code are on the correct sides: inward round nodes down and increase the lower-node weight; outward do the reverse. Cauchy then bounds the reciprocal average below by the reciprocal of a positive dual denominator for **any fixed dual weight**. The weight is chosen at a reference point and held fixed on its cell; it is never differentiated or used as an extra geometric moment.

The loss perspective `Q(D,E)=E/(1−exp(−E/D))` is jointly convex and increasing in both arguments, with continuous limits Q(D,0)=D, Q(0,E)=E. For the two-node tests, V=λV_plus is retained through both endpoints of each λ interval; it is not silently replaced by V_plus when the denominator also decreases in V. The separate convexities of the clipped denominator and E imply the needed corner bounds. For the small-s one-node test the denominator is independent of V, so replacing V by its upper bound is legitimate.

The packet calculation applies Jensen followed by a supporting plane to `exp(−A)/Q`. Lowering the positive tangent prefactor is safe even when its affine bracket is negative: the original integrand remains nonnegative. The exact log routine subtracts a rigorous tail bound, the exponential routine uses an upper Taylor approximation followed by upward squaring before reciprocation, and the perspective denominator uses a downward truncated positive series. The final quantities are rounded in the required adverse direction. Printed negative G235 angular receipts are intentional and are paid by its later polynomial and selector bounds.

The s→0 rescaling in G232 uses v=s/sqrt(1+s²), avoiding division by a tiny physical curvature. Its closed v boxes include0. At V=0 the angular Jensen loss and hinge term vanish directly, so the moment ratio r need not be defined.

## 4. Radial operator independently derived from the tube integral

This audit does not merely inherit the ODE from an older pressure interval. Put p=1+s², r_t=1+xst,

    R=b/p+2xs/p²,
    A=p/s+bx(s²−1)/p−2x²s/p²,
    k(t)=[−R+(1−bsx/p−2s²x²/p²)t+(s³x/p)t²]/r_t.

For the smooth signed-tube density without the sign weight,

    J(t)=exp(−t²/2−bt)(1+xst)_+^(1/x²)exp(−st/x),

direct rational expansion gives

    [−x²s²/p ∂ss+A∂s+1+bR]J=∂t(kJ).

Integration against C+(γ/2)sgn(t) contributes the jump `−γk(0)=γR`. The focal endpoint vanishes because 1/x²>1 and Gaussian decay handles infinity. Thus `L Y=γR` and

    L[4(1−Y)]=4[1+(b−γ)R].

The ODE is valid for the actual chord and the barred comparison constants alike. V174's enclosures ensure barred C±barred γ/2 dominate both actual weights; hence the barred F is below the actual F. The .021 endpoint estimate in the old G214 text is insufficient at the pressure ceiling; the corrected .02101 is valid and is used in the owned replay. Its polynomial operator and all later constants remain unchanged.

All three carrier arrays are exact integer data, not floating fitting outputs. Their left and compactified-right branches have exact C1 agreement. A negative minimum of F−P contradicts the positive reaction coefficient, including a minimum at the C1 join by a one-sided second derivative. The noncompact endpoint is controlled by F→4. These checks establish genuine continuous barriers, not sampled approximations.

### Differentiated carriers in G220/G229

For x≤.30, A≥p/s−.135, so `A min(s,1/s)>.995`. For Z=8min(s,1/s), `AZ−(x²s²/p)Z′≥7.60`. The displayed residual and uniform error estimates bound the opposite forcing by7.3384 in millionths. A positive crossing of E_s−Z would remain increasing along the subsequent ray and contradict bounded E. Apply the same argument to −E_s. The short-strip lower leading coefficient then gives |E_ss|<850 millionths.

Differentiating and eliminating E_ss gives exactly

    L E_x=g_x−2g/x+[2p/(xs)+b(s²−1)/p]E_s
                    +[2(1+bR)/x−bR_x]E.

The coefficients give the stated 200-millionth bound for x≥.25 and350-millionth bound for x≥.14. The derivative endpoints vanish by dominated differentiation of the true signed integral; its cutoff powers dominate the lost derivative powers and logarithms on these angle intervals. The polynomial carrier endpoints have exactly zero x derivative. This avoids estimating an artificial moving nodal slope.

At a true active node, F(S_i,i)=0 and the V174 offset makes L_s(S_i,i)=0 **exactly**. The remaining value equals

    −biS_i(f(S_i)−f_*)²
      +2f_*(B−biS_i)(f(S_i)−f_*),
    f(S_i)−f_*=.22(B−biS_i)/(S_i+sqrt(1−B)),

and therefore bounds .106(B−biS_i)² below. G220 integrates the verified radial second derivative first and then the first angle derivative. G226 interpolates the **whole true score at fixed s**, not only a stationary height.

The interpolation gap is charged to V using V175 §2 only. I independently reconstructed its extremal two-level argument and replayed its short polynomial: at fixed second/third moments a minimizing fourth moment has fifteen equal large slots and one small slot; the two half-interval minima in the resulting variance polynomial are .0412140791303 and .0403756295380. Hence `V≥15(x−.25)(1/sqrt15−x)`. G226's .437 times this product is below .030V. No use of V175's separate artificial-slope approximation is needed.

## 5. The physical lift and reset remain attached to the same field

V176 gives exactly

    ΔP=crM g_l−U_χ Δ(h²),  U_χ=1/[s(1−bsχ)].

Relative to the nonflat baseline this changes the scalar by

    δ[r min(s²,1)c(1−g_l)
          +(1/(1−bsχ)−1/(1−bsx))Δ(h²)].

This is G229.2. On the active interval χ=x; for s≥1 it is nonnegative. On the left any adverse part occurs below the lift plateau and is bounded by the explicit radial square. For x<.25 both reciprocal difference and c are nonnegative, so the same right-side monotonicity holds. The angular projection always uses the **raised physical height**, not the lower comparison baseline. The Simons primitive bonus is not needed for these spatial bounds.

For the true reset, `0≤1−S_x≤bx/2≤.12671x`. On s≤1,

    (s−S_x)²≤(1−s)²+.0482².

On s≥1 the additional charge beyond the old .967 reference is bounded by G222's explicit nonnegative W_x. The corrected G222-218/219 scripts subtract it from each right radial lower arm. It cannot be hidden in G217's much smaller interpolation remainder. All later packages use S_x directly.

The physical values match at x=.25, x=u, x=.25820, x=.30 and the radial knots .94,1,1.015,1.14,1.18,1.55,1.80,2.40. Bounds may change or use different auxiliary tangents on these seams; that does not change the physical field. The interval u<x<.25820 is explicitly covered by G226–228, so continuity at .25820 is not used to skip it.

## 6. Support and mean reductions: no incompatible pointwise optimizer

The exact support relation is

    (Σt_i(t_i−x)(zt_i−a))²=(xz−a)²≤V(da²−z²).

Also xz≥a by Cauchy/Hölder. These justify the variance tangents and denominator prices. Above the support seam, capping z at z0 is used only after checking the relevant tangent is nonnegative and the price weakens. G225 explicitly splits at x=.269 rather than extending a capped positive-gap argument into a negative gap. Below .25 the physical pure-high mean and sign conditions justify the stated raising of a comparison support; no physical field is altered.

The common mean m is never replaced locally by its optimal value. G215/G218 use a tangent whose combined two-square lower bound decreases up to m=.515. G223 and its descendants instead retain λ=.515−m≥0 and prove the full quadratic for this half-line. The difference matters near the seam where simply substituting .515 into the first square could increase it.

For `A+2Bλ+Cλ²`, the exact half-line test is C>0 and `A−min(B,0)²/C>0`. G223-family uses this convention. G234 uses `A+Bη+Cη²` and hence denominator4C. Common Bernstein degree and nonnegative argument make downward coefficient rounding valid. The added pre-cast checks close the implementation-level overflow premise; subsequent midpoint sums and adverse squared guards lie safely in int64 under the recorded magnitude bounds.

The physical support blend satisfies `.68η≤j≤η`; its exact ratio polynomial was independently checked. For fixed T=ηd_f+.515sζj, the G234 remainder is concave along the cone section, because both remaining squared coefficients are nonpositive. The section is a finite segment for s>0, so its two rays suffice. This is an analytic elimination of support, not a grid of supports.

G238's inequality `2(g+Tη)_+²≥4gTη+2T²η²` is valid even when g<0. G239's stronger near-seam perspective argument uses

    min_(v≥η)(g+Tv)²=(g+Tη)_+².

For fixed v the remaining η term is affine, so checking η=0 andη=v gives its two prescribed sufficient tests. The .775/.894 near-cone ratios and the ψ lower bound were independently checked in `local-checks.py`.

For G241/G242, the thirteen separated support factors have nonnegative Bernstein controls. If B_true≥B_floor and nonnegative A_true∈[A_floor,A_floor+1), then

    B_true A_true≥B_floor A_floor−max(−B_floor,0).

This proves the code's signed matrix correction. Its unrestricted-integer absolute-sum check precedes each int64 dot product. These are full polynomial sign certificates after analytic support elimination; their auxiliary tangents are not differentiated.

## 7. Clarification/repair in G229's negative-radius argument

The statement that `.106(B−blS_l)²≥.000428(.955−y)_+²` does not follow from **only** `lS_l>.955b` and the crude lower pressure endpoint: `.106(.25083)^4<.000428`. The bound itself is valid, and here is a short repair supplying the missing room.

Use `S_l≥1−b/8`, l=.25. For y≤.955,

    b(lS_l−by)/(.955−y)
      ≥b[.25−b(y+.03125)]/(.955−y).

This increases in y because `.25−.98625b>0`. Its minimum over y∈[.5,.955] is therefore at .5. The remaining function `b(.25−.53125b)/.455` is concave in b, so its minimum is at one of the two pressure endpoints. Exact squaring gives the claimed coefficient with additional margin `.00000967862339735` beyond .000428. The subsequent square completion and negative discriminant in G229 then pass exactly. This is a completed local justification, not an unresolved sign issue.

No other substantive issue was identified in the analytic reductions. The assigned finite replay queue is now complete; the remaining scope limit is the separately owned normalization/moment/mean/derivative premises.

## 8. Coverage map and replay dependencies

All ranges refer to the same k16 physical trial and both selector alternatives.

| Spatial region | Analytic packages | Required fresh certificates |
|---|---|---|
| x=.30–.38, s=.94–1.14, all supports | G213–219 with G222 | G213/G216; G222-214; G215/G217; G222-218/219 |
| x=.25820–.30, s=.94–1.14 | G220–225 | G220/G221; G223/G224/G225 |
| x=.25–.25820, s=.94–1.14 | G226–228 | G226-angle/replay; G227; G228 radial/seam |
| x=.14–.25, s=.94–1.14 | G229–231 | G229 carrier/angle; G230; G231 radial/seam |
| x=.14–.38, 0<s≤.94 | G232–234 | G232; G233; G234 |
| x=.14–.38, s=1.80–2.40 | G235–236 | G235; G236 |
| x=.14–.25820, s=1.14–1.80 | G237–238 | G237; G238 |
| x=.25820–.30, s=1.14–1.80 | G237/G239 | G239-near and G239-far |
| x=.30–.38, s=1.14–1.80 | G240–242 | G240; G241; all three G242 arms |

Closed rectangle endpoints and the original one-sided branch choices are preserved. In particular, zero curvature/variance and pure support are handled by their stated continuous limits; no reciprocal is evaluated at a forbidden zero denominator. The only geometric zero case of a few scalar comparisons is harmless to R294, which requires the non-strict pointwise inequality and obtains strictness from the positive T133 contact.

## 9. Completed verification and exact limits

The serial process finished with exit code zero. All 36 job records have return code zero, and the independent validator passed after completion. Particularly, the repaired true-reset companions G222-214/218/219 were run, the narrow u<x<.25820 seam was included, and the final G242 arms produced respectively 24,28,24 rows with four strictly positive lower controls per row. G241 produced its four rows with three positive controls each. The supplemental exact radial ODE, derivative cancellation, support-cone, variance-bridge and G229 repair checks also passed.

For reproduction, the interpreter is `python3` (Python 3.12 with SymPy and NumPy). The driver command from the replay folder is `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u run.py`; it skips successful indices in the existing result record. `validate.py` uses only the Python standard library and may be run independently as `python3 validate.py > validation.json`.

None of this audit proves R294's global mean, rank roofs, clipped inverse regression, compensated derivative estimate or global selector disjunction. In particular, normalization and V174's offset enclosures, V176's physical-lift bounds, and R184/R184a/R195/B189 remain external premises checked in the other assigned lanes. The conclusion here is the spatial implication for the actual fixed field, each selector separately, with the one .04675G allocation and no dilation credit needed in this column.

# Shared high-band foundations: independent derivation audit

17 December 2026. Reviewer: midhigh. Source snapshot: `base-edition`, `src/`. This supplements `reports/midhigh.md`. Original sources were not modified.

## Verdict, scope and two presentation repairs

The shared residual and cancellation lemmas examined here are valid under their stated geometric, spectral and, where explicitly required, free-line hypotheses. I found no sign reversal, uncharged reuse of a residual, or invalid commutation in T223/T225, V231–233, or T229–231. The V229/V230 transport derivation has the required global signs; its scalar replays are recorded below. This does not independently establish the global contact construction, free-line permission, odd gap or angular dual inputs assigned to other auditors.

Two clarifications should be carried into any standalone proof:

1. **Pin the right R156.** V229 §1 and R192's scalar curvature tangent use `RANK-R156-RECIPROCAL-CONCAVITY-AND-EXTERIOR-REVERSE.md`, §1. They do not use `R156-RELATIVE-INVERSE-NORMAL-PRESSURE-PRICE.md`, whose theorem is a small-pressure asymptotic regression statement. This is a citation repair; the required concavity lemma is available and was checked here.
2. **Put `0<b<2` in the statement of V232.1.** Its proof explicitly assumes this to make `H(t)=1−bt+t²` positive. Every current consumer has b<.38, so this is not a gap in the exclusions. The boxed formula should not be exported with only b>0.

No consumer needs a new mathematical restriction or numerical constant as a result of this audit.

## T223 and T225: the same shell on two parities

I derived the identities with the nonnegative drift `L=−Δ+X·∇`, `P=au−1`, and the centered squared radius `H=a²(|Y|²−E|Y|²)`. In particular

`LH=2H−2BP`, `E|∇H|²=4S`, `EH²=2S+Bh`, `E∇H·∇p=2k`, `h=k+Bv`.

The pressure identity is also consistent with these signs. Weighted divergence of A² gives

`E[u tr A³]=Eq + E[q(|Y|²−d−bu)]/2`.

Since `E(qP)=Λ`, one obtains `x=EqH−BΛ=2a²(E[u tr A³]−Eq)=2a²(Ξ+Λ−v)`. Thus the x used in T223/V231 is neither `R/b²` nor T225's W.

The even block on P,H has entries `Λ−2v`, `w−2h`, `E(1−q)H²−2Bh`, where `w=EqH`. The odd Schur block on ν,Hν has entries `R`, `w−BΓ`, `4S+E(q−1)H²+B²Γ`. Adding their Schur inequalities cancels the entire curvature-weighted H² term. Substituting w=x+BΛ and h=k+Bv gives exactly

`x²/R + (x−2k)²/(Λ−2v) ≤ 4S+2Bk`.

The support/radius Gram inequality is `k²≤v(2S−Bk)`. Adding twice this inequality divided by v and completing the k-square gives T223.2. The two estimates concern the identical shell and normal regression error; there is no second independent radial variance.

For T225 set `x_normal=R/b²`, `v'=v/b²`, `j=k/(ab)`, `W=x/(2ab)`. Dividing T223.1 by 4a² yields its displayed normalized inequality. At `r=j/2−v'>0`, the second constraint becomes

`4r²+4(1+b²)(v')² ≤ 2[D−(4+b²)r]v'`.

AM–GM therefore gives `r≤D/[4+b²+4√(1+b²)]`, which proves T225.1 with the stated factor, including its weaker `1+b²/8` version. Young's elimination in T225.2 then cancels the coefficient of the **same** `R/b²` exactly. Cases with a zero denominator are handled in the original positive block, where the associated cross entry vanishes; they are not limits of an arbitrary quotient.

## V231 and V234: regressions and the free-line payment

The skew cancellation in V231.1 is valid. For constant skew J, weighted divergence of Jν is `ν·JY`, while `∇H·Jν=−2a²ν·JY`. Testing with 1,H shows `EHνYᵀ` is symmetric. Pairing `LH=2H−2BP` with the drift of YYᵀ then gives

`EHνYᵀ=a EPYYᵀ−aΔ`.

Consequently `W=Hν−aPY` obeys `EWYᵀ=−aΔ`, `Eν·W=−v`, and `E|W|²=t−2h+(1+D)v−EHP²`. Regressing W and ν against Y gives V231.2. In its cross term, use `FΣ⁻¹=(N−C)F⁻¹` and cyclicity of trace in that order; no interchange of F and Σ is needed.

For `f=H−zP`, I recomputed both parity crosses and diagonal sums. They are exactly those in V231.3. After subtracting the two Schur squares, the coefficient of z is

`2[x(Γ+δ)/R−4k]`,

and that of z² is `2d_p−Λ+η−(Λ+δ)²/R`. The discriminant gives V231.3. Completing the remaining k-square gives V231.4, including the `8v(1−2v/Λ)` term in the denominator. This computation is also independently expanded in `high_foundations.py`.

The V234 q-weighted and odd matrices retain the correct off-diagonal term `4k−w−Bδ` between Pν,Hν. It does not reduce to `2k−Bδ`. This matters in every later dual combination.

V231.5 genuinely needs free-line odd stability. With `Q₁(f)=E(|∇f|²−q|f|²)`, the tests `aY+pν` and `apY` give:

- `Q₁(aY+pν)=a²Q₁(Y)−d_p`;
- `(L−q)(apY)=a(BX−2∇p)`, which is tangent;
- their cross is `B(D−v)−2k`;
- the second diagonal is `B(D−v)+(B−2)h−EHP²`.

For the last identity, integrate `X·∇(p²)` using `div_γ X=(BP−H)/a²`. This independently fixes the potentially ambiguous signs of h and `EHP²`. Ordinary even stability alone does not imply this determinant. T230 explicitly invokes it only for an actual dimension-free winner whose Gaussian-line extension remains minimizing.

## V232 and V233: noncommuting moment laws

Put `T=Σ⁻¹/²FΣ⁻¹/²`, `J=Σ⁻¹/²CΣ⁻¹/²`. The covariance identity is exactly

`Σ⁻¹=I−bT+T²+J`.

At `0<b<2`, `H(T)=I−bT+T²` is positive. In a T eigenbasis, `w_i=(ΣJ)_ii=1−Σ_ii H(t_i)≥0`, because `Σ≤H(T)⁻¹`. Their sum is tr C. Hence

`tr(CFΣ⁻¹)=Σ_i w_i t_i≥g tr C`

when T≥gI. This is a scalar trace consequence of the Riccati identity, not a numerical-range claim about an arbitrary product of positive matrices. Expanding `Δ=FΣ⁻¹F−aF+C` gives V232's cubic plus this cross term and `tr(CF⁻¹C)`. Weighted Cauchy and the trace Cauchy bound `tr(CF⁻¹C)≥a(tr C)²` give V232.1. Its denominator is the nonnegative moment mass `a² I(t−g)`; a zero denominator imposes the matching numerator constraint.

The transfer from R27 to `T−gI≥ℓJ` is valid without commuting J,T: expand the quadratic at g and discard its negative square and nonpositive constant, after checking g is below the smaller root. The later V233 hypotheses verify that root branch, not merely positivity of the quadratic at some unknown point.

For V233's second physical floor write `U=T−GI` and `J=U¹/² Q U¹/²`, `0≤Q≤I/.38`. Since `0≤U≤.657I`, square completion gives `Sym(UQ)≥−.657 I/(4·.38)`. This yields `Sym(UΣ⁻¹)≥0`; congruence gives `Sym(FΣ⁻¹)≥GI`. The first pencil uses the R245 square supplied by the shared matrix audit; its local scalar requirements `1≤q<5.1`, `1+w²−bw>.981`, `1−3G²q<.95` are sufficient for the displayed inequality. No simultaneous diagonalization was inserted.

The V233 spectral law is weighted by **bF**, not M or P. I checked its four exact moments and the inverse predictor `ΣF⁻¹ν`. The corrected square for angular T expands as

`T ≥ I((1−b²v)(v−y)²) −2b²(y−g)e + yR²/(1−B)`.

The interior polynomial identity has only a multiple of v−y left after removing its nonnegative remainder `b²(v−g)(z−v)(v−y−t)²/v`; that first moment integrates to zero. A fresh symbolic expansion verifies this identity, not just its endpoints.

## T229: inverse spread and its endpoint comparison

The positional residual `Y−ΣF⁻¹ν` is L²-orthogonal to Y, since its pairing with Y is `Σ−ΣF⁻¹F=0`. V236.1 is valid: the unshifted Schur form annihilates Y; after subtracting a position combination to make a test ν-orthogonal, use the shifted T213 inequality and `(bF+σΣ)⁻¹≤(σΣ)⁻¹`. This gives `Uform(f)≥σ||(I−P_Y)f||²`, without the whole-norm discount incorrectly excluded in T226. Squaring against the actual residual proves T229.1, with cross `(h−BD)/a+(β+B)m_{−1}`.

For the noncommuting correction write `J₀=H₀⁻¹/²JH₀⁻¹/²`, `A₀=(I+J₀)⁻¹` and `Q=T⁻¹`. Then `U_inv=tr(A₀QJ₀Q)` and `m_{−2}=tr(A₀J₀Q²)`. In the common A₀,J₀ eigenbasis, the off-diagonal coefficient of their difference is exactly

`(d_i−d_j)²/[(1+d_i)(1+d_j)]`.

Thus the difference is nonnegative. It is unchanged by replacing Q with Q−θI. Bounding A₀ by I and `J₀²A₀≤||J₀||A₀J₀` gives the claimed upper bound; `||J₀||≤w²/(4−b²)` follows from `J≤w²I/4` and `H₀≥(1−b²/4)I`. This step retains the spread of the inverse residual; it does not set U_inv equal to m_{−2}.

Subtracting the proposed endpoint value in T229.3 factors exactly as

`(X−x)[(1−c₀)qX+(1+c₀)qx+ℓ/(Xx)−p]`.

Here `0<x≤X`; the stated AM–GM condition is sufficient, including q=0 or ℓ=0. The coefficient `.110` is a valid upper bound for `.657²/(4−.2714²)`.

## T230 and T231: exact combinations and no double recovery

I expanded the three parity/curvature squares, the V231.5 determinant in direction `(1,−ρ)`, and the support-gradient square. The `d_p` terms cancel exactly. Replacing `−EHP²` by `(1+D)v` is in the upper direction because its coefficient is `α²ρ²≥0`. The resulting coefficients equal V235 §2. Subtracting t times T229.1 gives exactly T230.2, including the added `2σtp₀b` in A' and subtracted `2σtp₀/a` in H₁. Fresh symbolic checks record both identities.

Eliminating T in T230 yields a nonpositive expression. Subtracting the nonnegative first-comparison slack times γ preserves that sign. Replacing the inverse-law combination by T229's **lower** endpoint also preserves the nonpositive upper bound. Finally `e_*=σ tr C/b²∈[0,e]` gives the four nonnegative variables. These directions are consistent.

In T231 the normal-column lower bound uses the same final angular residual that V233 spent on its trace square. Pointwise its trace dominates the ν-column, and T221 gives

`E[XᵀAJᵀν]=−(Γ+δ)/(2a)`.

Cauchy against `A¹/²X` yields `y(Γ+δ)²/(4k)`. This **replaces** `yR²/(1−B)`; adding both would be invalid. At k=0 the cross vanishes. Replacing the old support square by the φ-shifted square adds at most

`η[(2uB+u²bw)Γ+2u(B+j₀)δ]`.

With the stated u, its δ term cancels the normal-column tangent exactly. The resulting change has the displayed positive increment to H₁ and negative B times that increment to V₁. They must be tested after modification. A new symbolic check confirms all three coefficient changes, including the common Γ contribution to L₂,E₃,E₄.

## Exterior transport: global signs and physical joins

Let `g_a(q)=∫ exp(−bt−t²/2−qI_a(t))dt`, `F_a=∂_a g_a`, `q₀=1−ab`. The correct R156 scalar lemma proves concavity in a for `0≤√q≤3`, independently of its later small-pressure application. I checked its integration by parts: `A_t²/p` vanishes at t=0, Gaussian decay kills infinity, and the power series has zero coefficients at 0,1, positive coefficients at 2–5, and nonnegative coefficients thereafter. Differentiation is dominated by polynomial Gaussian envelopes on each closed parameter interval used here.

For the global q-tangent, S98zy's transported weight decreases when a≤b, as holds at these contacts. It gives `F_a''≤0` through q=2. Beyond q=2, the bound on `E₁γ` is below 1/2, forcing `F_a'<0`. At q₀<1 the tangent slope is nonnegative. Therefore the q₀ tangent is an upper bound on all q≥0, not just near q₀. Crucially, it is applied after writing

`g_a(q)+(θ−a)F_a(q)=[g_a(q)−aF_a(q)]+θF_a(q)`,

with θ≥0. Applying an upper tangent directly to the signed coefficient θ−a would be unjustified.

The transported measure for `g_a−aF_a` is nonnegative. To see its form directly, set w=√(2I), r=aw, T=t/w and J=dt/dw=1/T+r. At fixed w, `a t_a=w(J−T)`. Its density is

`exp(−bt−t²/2) J [1/T²+(b+t)w(J−T)]`.

Both terms are nonnegative. Factoring out `exp(−bw−w²/2)` gives the bound `e^(−X)(j₀+j₁X)` of V229.3. Replacing T by its lower T₀ raises j₀,j₁, while the actual X is at least X₀. The two polynomial regimes cover r≤.34 and r≥.34 for V229, with continuity at zero and the join. Later R308/311 variants use their recorded .35 split, already replayed in `midhigh.md`.

The Gaussian moment upper bounds multiply positive factors by even Taylor upper polynomials; the lower bounds use Jensen and the globally valid cubic lower polynomial for the exponential. The lower Jensen exponent decreases with b: its b-dependent integrand derivative is `−w(1−r/6+r²/36)<0`. All outer q factors are positive on the used parameter intervals. The five-moment remainder compares a positive exponential tangent remainder before integrating, so alternating polynomial coefficients are paired with their adverse endpoint moments. The half-angle polynomial covers the entire finite s≥0; its endpoint at infinity is only a limiting scalar test.

For s>3, the scalar curvature concavity is not asserted. The negative-slope remainder plus the R156 tail replacement is used instead. The tail upper bound decreases with s while `.019(s−t_*)²(s+t_*)` increases for s≥3; the worst endpoint s=3 satisfies the inequality at the actual t_* and a ceilings. At s=3 both descriptions are valid. These are pointwise scalar comparisons for the same field, not spatially differentiated test-field selections.

V230 adds the same tail **bound** in two separate inequalities and explicitly includes both payments in M. Its z cancellation is exact: Young's `+z/(4A₀)` cancels the angular `−ωz/(4ωA₀)`. Its n-dependent dual coefficient increases for n∈[1/2,1], the remaining Z square is completed once, and the final X,Y square has a positive epsilon and positive determinant. The net T coefficient is negative only after the applicable L/T bound is inserted. No signed b-dependent bracket is rounded across an uncontrolled sign in these rows.

## Pressure endpoints, effective dimensions and evidence

R216's direct exact CDF replay previously passed all six k9–14 rows. I additionally read and replayed `G289.py`, which uses the directed chi recurrence, a different computation from the integrated exponential-polynomial formula. All its k9–21 inputs passed. The minimum tie-density separation was **1.4990192695829633e−11**. For k15 and k16 the minima were **6.427603368535951e−10** and **9.173775504657151e−10**. All radius intervals lie beyond their density modes; the density endpoint directions are therefore correct.

The intervals relevant to the remaining ledger are:

| k | Strict lower pressure | Strict upper pressure |
|---:|---:|---:|
| 9 | .33492 | .34098 |
| 10 | .31766 | .32285 |
| 11 | .30281 | .30731 |
| 12 | .28985 | .29381 |
| 13 | .27842 | .28194 |
| 14 | .26824 | .27140 |
| 15 | .25910 | .26195 |
| 16 | .25083684 | .25341739 |

The k17 upper endpoint is below .24568. The apparent gap to the k16 lower endpoint is genuine; no pressure interpolation between different maximizing ties is needed. At k21, .22 is a pressure cut and its true lower endpoint lies below .22; the replay checks that direction explicitly. These calculations require the previously proved ordered single-crossing property to identify the unique adjacent knot.

The R240 derivative transport was checked analytically from its Rayleigh likelihood-ratio comparison. Along a fixed-hazard knot `D_b+x'D_c=0`, with `D_c>0`; its strict directional sign gives `x'>3−b`. The actual knot satisfies `x/b≥1−.913b²≥1−b²`, so the stronger branch applies. It follows that both x and x/b increase along the knot, and integration yields R216's coupled upper line. This is the justification for transferring endpoint inverse-radius and ratio bounds to the chord interior; the endpoint arithmetic alone would not supply it.

## Replay record and remaining dependencies

All added artifacts are under `replays/midhigh/`:

- `high_foundations.py` and `.replay.log`: fresh symbolic expansions of the parity sums, V231 shift, V235/T230 combined dual, V233 scalar identity, T229 endpoint factor and T231 covariance cancellation; all passed.
- `T230.py` and `.replay.log`: all six affine lower bounds passed. The smallest cleared margin is **1.0240441779893227e−6**. The six scaled-down integers reproduce as 478852, 762952, 1024, 111030, 110573, 29630.
- `G289.py` and `.replay.log`: all directed recurrence endpoint checks passed, as above.
- `exterior_foundations.py` and `.log`: the actual V229/V230 moment and density inputs, five transport rows, three reflected prices, R156 low series coefficients and R240 all-interval directional controls. Final values are recorded in the completion note below.
- `R309.py.replay.log`: all eight elevated degree-(100,5) controls passed; minima by k12 endpoint/order are .0001655196865326062, .011104419301846101, .0028696548039394824, .009490048729450074; by k11 they are .0022650578402601345, .010291543808419014, .0049390098424312604, .00831315548355033. Its first-coordinate quartic minimum is .004867440234012832. These results were sent to the parent for the midlow audit.

The T230 scalar verification covers its stated rectangular aperture, including the harmless enlargement below D=.148 where D remains positive. It does not independently establish the R221/G273–4 aperture or the angular dual and odd-gap inputs owned by other auditors. R193, R245's general square theorem, the angular shape reduction and the spectral theorem remain shared dependencies. The present audit verifies their interfaces and does not silently promote their source statements to accepted global claims.

### Completed exterior replay

`exterior_foundations.py` exited 0. Its actual V229 density-polynomial relative minima are `.0410231236655552`, `.000050271969203833774`, and `7.78951555710139e−9`, all positive. The five moment/transport substitutions satisfy their F,G, ell,d0 and coherent-remainder bounds, including the V230 extensions through a=.212. Their smallest coherent remainder control is `.008859546781434495`. The derived V230 prices are **.23172109027984233**, **.21984901011883237**, **.2035127720855448**, below .232, .220, .204 respectively. The net T coefficients are negative in all three rows: approximately −.000991970, −.001482358, −.000852339.

The R156 series coefficients at orders 2–5 are exactly `1/180`, `1/70`, `17/700`, `163/4725`; orders 0,1 vanish and all later terms are nonnegative by the displayed formula. The R240 directional polynomials have positive all-interval Bernstein minima **.009170249980849584** and **.002608333333333333** on b∈[0,.38], covering both branch choices. No sampled sign check was used for these conclusions.

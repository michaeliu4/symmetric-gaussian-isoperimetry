# Shared angular-shape and two-atom audit — 17 December 2026

**Verdict.** The S98zzy two-atom Loewner/ellipsoid transfer is valid, including zero padding and singular endpoint cases. The shape modification in R271 preserves the exact transfer. R306 correctly uses the **pressure-independent pointwise** R271 inequality at new pressure windows, rather than extending R271's pressure-restricted integrated numerical bound. G267's virtual-center reflection, covariance constants and shell interface check out on its stated aperture. No substantive mathematical gap found in these shared steps.

This audit independently reconstructs the underlying Gauss divergence and scalar ground identity, so the conclusion does not rest solely on references to unavailable bare `V93.md`/`V95.md` names. It does not audit the global existence/regularity reduction, each downstream metric/cubic certificate, or arbitrary extensions of G267 beyond its aperture.

## 1. Which versions and which claims

Read originals from snapshot `base-edition`: `S98zzy.md`, **`R271.md` titled “Let the angular shape equation pay part of its own derivative bill”**, `R215.md`, `R218.md`, `R306.md`, `G170-JOINT-GAUSS-AND-ANGULAR-DERIVATIVE.md`, `G173-DIRECTIONAL-CODAZZI-CONTRACTION.md`, `G264.md`, `G266.md`, `G267.md`, `R305.md`, `T225.md`, and the S99i/j consumers. `R271-intersection.md` is an unrelated later pressure result and must not replace the angular source.

The independent original-script replays here are `S98zzy.js`, `R271.js`, `R215.js`, `R218.js`. All returned zero and positive exact Bernstein controls. Copies, `shape-originals.sha256`, `shape-results.json`, and `*.shape.out` are in `replays/spectral/`. R306's seven additional tuple replays were performed by MidHigh; I read R306.js and independently audited its matrix construction and domain, rather than rerunning the same seven tuples. `shape-interface.py` independently reconstructs the G267 large-s quartics and rational interface constants; its complete output is `shape-interface.out`.

The conclusions involve a real symmetric curvature tensor with a fully symmetric Codazzi derivative tensor. The 2×2 moment-matrix comparison is a genuine Loewner comparison (and extends to complex test coefficients by real/imaginary splitting). It is not a classification of hypersurfaces or a blanket inequality for unrestricted matrix derivatives.

## 2. Recovering the Gauss identity directly

Let A=dν≥0, s²=q=tr A², α=A/s, χ=tr α³, and

    K=|∇A|²−|∇s|²,   G=tr A⁴−(tr A³)²/q.

Use the smooth compact stationary hypotheses, H=tr A=u−b, ∇H=A X, X=Y^top. In a principal frame set C_ijl=∇_i A_jl and g_i=∂_i s. Define the globally tensorial tangent vector

    W=A∇(tr A³)/3−A²∇q/2.

The weighted divergence of W has cancellation of its drift terms against the ∇H terms, because div A=∇H and div A²=A∇H+∇q/2. Thus

    div_G W = A:Hess(tr A³)/3−A²:Hess q/2−|∇q|²/4.

The derivative-square terms, divided by q, equal

    Σ_ijl [α_j(α_i+α_l)−α_l²] C_ijl²−|∇s|².

For the second derivatives, Codazzi and Gauss give

    ∇_ii A_jj−∇_jj A_ii=κ_i κ_j(κ_j−κ_i).

Pairing i,j in the remaining weighted sum yields

    (1/2)Σ_ij κ_i²κ_j²(κ_i−κ_j)²=q G.

Finally differentiating 1/q adds

    −2Σ_i g_i[α_i Σ_j α_j² C_ijj−α_i²g_i].

Consequently `div_G(W/q)=G+P`, with P exactly the displayed G170 tensor. Compact integration proves **EP=−EG**, with the sign used in every shape certificate. This derivation is invariant; repeated principal curvatures cause no differentiated eigenvector terms.

For b≥0, convexity and compactness give s>0: the nonnegative H satisfies `D H=(1−q)H−bq≤H`, so a zero minimum forces H≡0 by the strong maximum principle, impossible for a compact full-dimensional convex boundary. Hence all normalizations are legitimate under the applications here. Alternatively this identity can be established with the usual regularized denominators before taking a limit.

The scalar ground identity also follows directly from Simons:

    D s=(1−q)s−b s²χ+K/s,
    Q(sψ)=E[q|∇ψ|²+(b s³χ−K−2q)ψ²].

This is the V95 identity actually needed by R306; it is not an additional spectral assumption.

## 3. Why the off-axis extremum has two atoms

For nonnegative z_1,…,z_(m+1) with Σz²=1 and Σz³=w, define l,v by

    m l²+v²=1,   m l³+v³=w,   0≤l≤v.

The function `v³+(1−v²)^(3/2)/sqrt(m)` is increasing for `v≥1/sqrt(m+1)`. Applying the power-mean inequality to all entries except a largest one shows max z_j≤v. Hence the two-atom law has the required moments and dominates the support endpoint, rather than merely matching two sample moments.

For τ>0 and l>0 put `r=(τ+2/l+1/v)^−1`. There is a cubic of the special form A0+B0 y²+C0 y³ such that

    (1+τy)(A0+B0y²+C0y³)−y²
      =γ(y−l)²(v−y)(y+r),   γ>0.

To see existence and sign, choose γ by evaluating at y=−1/τ; both sides there are negative. The numerator is then divisible by 1+τy. The definition of r makes the quotient's linear coefficient zero, since the right-hand product's logarithmic derivative at zero is τ. On 0≤y≤v the right side is nonnegative. Summing this majorant gives the upper bound for Σz²/(1+τz), using only the number of slots and the two fixed moments, with equality at l,…,l,v.

For an arbitrary test vector (a,b), divide `(a+by)²` by 1+τy. The remainder is `(a−b/τ)²≥0`; the quotient is affine and is priced exactly by Σz² and Σz³. Therefore

    Σ z_j²/(1+τz_j) (1,z_j)^T(1,z_j)
      ≤ H_τ(l,…,l,v)

in Loewner order. τ=0 follows by continuity. l=0 means a single entry is one, so the replacement is exact. This proves S98zzy (Y.1), not merely its upper-left entry.

At a singleton, all remaining derivative dependence is through moments R,Z and a positive diagonal cost `Σ(D0+c1 r_j)v_j²`, with D0>0 and c1≥0. The attainable moment pair at fixed cost is an ellipsoid whose support matrix is the displayed Hτ. Loewner domination means ellipsoid containment. Consequently the same R,Z can be realized on the two-atom spectrum with no larger diagonal cost. All other terms of the quadratic are unchanged. This remains true for singular ellipsoids via support functions/pseudoinverses or a positive regularization limit.

Appending zero principal fractions is valid: it preserves χ, R,Z and the original tensor, and the added derivative slots may be set to zero. Replacing the padded spectrum is a relaxation of the local quadratic problem. It is not an assertion that the new spectrum is realized by a stationary body. For tangent d≤32 the padded off-axis multiplicity is m=30; for d≤47 it is m=45. These counts do not mean ambient dimension 32 or 47.

## 4. The shape term does not invalidate the transfer

From Simons and differentiation of tr α³ under invariant measure q dE,

    E(2 L_α−χK)=b E s³ V,
    L_α=q Σ_i tr(α(∇_iα)²),   V=tr α⁴−χ².

The factor 2 and the sign follow from the noncommuting trace derivative `D tr α³=3tr(α²Dα)+6Σtr(α(∇α)²)`; cyclicity suffices, and no matrices are simultaneously diagonalized after differentiation.

For a singleton t=α_i, remaining fractions r_j, derivatives v_j=C_ijj, g=t v_i+R, the additional quadratic is exactly

    (2t−χ)v_i²+Σ(2t+4r_j−3χ)v_j²
       −4(t²v_i+Z)g+3χg².

Thus the positive off-axis diagonal in the combined form is

    D0+(4ot+4λ)r_j,
    D0=3C−ot²+λ(2t−3χ)>0.

Indeed χ≤1 and convexity of `ot²−2λt+3λ` on [0,1] give

    D0≥3C−max(o+λ,3λ)>0.

The residual coupling still uses only R,Z. Therefore the same ellipsoid transfer applies with the updated τ; reusing the old τ would be wrong, but neither the proof nor the scripts do so.

For all-distinct derivative triples, if W is the sum of their three squared fractions, the Gauss coefficient is ≥−W/3 and the shape coefficient ≥2W/3−1. Thus `C>max(λ,(o+λ)/3)` suffices. `shape-interface.py` checks these strict diagonal/distinct-slot conditions for all eleven old/new parameter tuples.

After the transfer, write p=h²=1−t², P0=m l², P1=v², χ=t³+w h³. Expanding the preceding singleton expression and dividing by p yields precisely R271's four updates:

    A: t(2−3t²)+wh(3t²−1),
    B_i: −2t²−2thz_i+3tχ,
    J_ij: p[3χ−2h(z_i+z_j)],
    F_i: 2t+4hz_i−3χ+P_i p(3χ−4hz_i).

F_i already includes the diagonal J_ii contribution; adding it a second time would be erroneous. I checked this expansion against the original Codazzi block, not only the printed determinant formulas. The unmodified block follows directly by collecting the iii and ijj terms in the Gauss tensor; the latter has three occurrences.

## 5. Exact matrices, endpoints and arithmetic

The rational coordinates

    t=2u/(1+u²), h=(1−u²)/(1+u²),
    l=2y/(1+m y²), v=(1−m y²)/(1+m y²)

cover every required t and every ordered two-atom law for 0≤u≤1 and `0≤y≤1/(1+sqrt(m+1))`. The certified endpoint .15226 for m30 and .1285 for m45 is slightly larger. The extra region need not maintain l≤v; positivity there is simply a harmless stronger certificate. On the physical range all clearing denominators are strictly positive.

The shape minor degrees after exact cancellation are (12,12), (18,22), (24,24). The JS code builds the three leading principal minors, including the terms with P0/P1 and the sign `+2P0P1 B E J`. Its `divAxis` is exact polynomial division by 1+u² or 1+m y²: it subtracts the shifted coefficient recurrence and accepts the division only if the last two coefficient rows vanish. These factors are positive everywhere at issue, so no sign is lost. Its BigInt Bernstein transform is the exact standard power-to-Bernstein formula; Number conversion occurs only after the scaled integer lower bound has been computed. The returned positive values certify all coefficients, not samples.

Fresh replay minima over all rectangles:

| Certificate | Parameters / slots | Three minimum controls |
|---|---|---|
| R271 | λ=1.1, C=1.915, o=3.552; d≤47 | .815, 1.992675, .539641085111877 |
| R271 | λ=1.9, C=4.900, o=9.608; d≤47 | 3, 27, 2.43507495616491 |
| R215 | λ=1.17, C=2.50, o=4.8744; d≤32 | 1.33, 5.3067, .182395867146004 |
| R218 | λ=1.17, C=2.55, o=4.8744; d≤47 | 1.38, 5.7132, 1.288751451823529 |

S98zzy's three unmodified pairs also passed their full replays. MidHigh's seven R306 tuples add the four m30 and three m45 entries listed in R306.js, with cuts u=(0,.45,.57,1), y=(0,.05,.15226) or (0,.05,.1285). Those seven plus the two 4.5 rows from R215/R218 are the complete R306 §3 table. At p=0 (t=1), the original block is nonnegative directly; at l=0 an absent group costs only the positive diagonal. Thus division/limiting notation leaves no omitted endpoint.

## 6. Correct pressure scope of R306

R271's **integrated** estimate with the numerical tail surcharge `.051 λ b EH` assumes b≤.254 and t≥.967. Its **pointwise** inequality

    C K+o P+λ(2L_α−χK)≥q|∇χ|²

has no b or t in it; it depends on the slot cap and the certified tuple only. R306 imports this pointwise inequality and performs a new combined pressure estimate. That is legitimate at k11–14 and is not extrapolation of the `.051` bound.

For any actual center ν′∈[1/sqrt(d),1], `χ(χ−ν′)²≤hχ` if `hχ≥max((1−1/sqrt(d))²,4/27)`. For ν′≤χ, the first term suffices; for ν′≥χ maximize χ(1−χ)² to obtain 4/27.

With o=ω+κλ and `e=κt/b−1≥λ/(54hχ)`, the shared potential bound (306.1) follows. For s≥b/κ the shape term is nonpositive and the elementary cubic identity handles the first term. For s<b/κ<t, substitute r=s/(t−s); `r(1−er)≤1/(4e)` gives the required quartic inequality. Together with the ground identity and the shape/Gauss identities it yields

    Q(f)+(2−5bt/4)Ef²
      ≤b²(Ck−ωz+U hχ H),   f=s(χ−ν), Ef=0.

The nonpositive `−K(χ−ν)²` is dropped once. The angular center remains the actual s-weighted mean here. In particular the spectral/ordinary stability input is Q(f)≥0 for this even mean-zero f; there is no spare-line premise.

R306's later two-tail-cost square completion is also consistently normalized. The nonnegative whole coefficient of b² is increased to U² **before** expansion, and `(1−r)B(1−m²X²)` is increased to B_plus as a whole. Those operations explain apparently adverse B_plus/U² occurrences in the printed negative-square coefficient. A termwise sign substitution would not justify them.

## 7. G267: exact constants and interfaces

G267 is valid only for its stated ordinary even-stable positive-contact/odd-gap setting with

    d≤47, .26824≤b≤.3074, .14≤a≤.241, Es≥.85,

and either the actual angular center ≤.50 or the stated virtual-center expression ≤.50. It does not assume a tail estimate or L/T bound.

The covariance identity (264.2) is exact and uses EP=0. The same-sign case uses χ,ν≥.145, valid since d≤47; the lower brace bound >−.125 and the simple Young inequality pay .15P² and 2.20(s−mp)². For opposite signs with s≤1.9 the quoted direct bound is valid. At s>1.9, P<0 and `−P≤1−.14(s+.26824)` on its physical interval; the relevant ratio increases up to that ceiling. I independently expanded its remaining quartic after m=.85+.132r and discarded only the nonnegative cubic on the physical region. The three Bernstein-in-m quartic residuals are

    .1763355734399723, .18551261152477455, .1989982387861844,

with positive constant terms 1.36439282090917, .9290061086909234, .5241126594980221. Completing squares therefore proves the entire unbounded-s comparison; no s-grid or missing tail is involved.

For the virtual center use n=1 if ν≤.50 and n=.50/ν otherwise. The increase of the exact reflection is

    (1−n)[(1−B)Eθ−Eqθ]/b≥0.

This uses the virtual-center hypothesis and leaves f=θ−νs centered at the **true** mean. In the residual Cauchy calculation n≥.5, so `|2n−1−m²|≤.982²`, and `2−.982⁴/1.615>1.42`. The remaining center factor is nν≤.50 while the favorable term keeps the actual mν. Thus no false bound ν≤.50 has been substituted into a geometric identity.

The R306 tuple used is the **47-slot** `(C,λ,o)=(2.78,1.33,5.399)`. With κ=.34, ω=4.94, its effective o is 5.3922≤5.399. The stronger certified o may safely be reduced after integration because EG≥0. Equivalently retain the original o and discard the positive `(5.399−5.3922)EG` credit. It is **not** valid to infer pointwise monotonicity in o since P has no pointwise sign; this should be made explicit when presenting the proof. The combined pressure threshold and `2−5U(.982)/4>1.615` pass exactly.

The independent rational final completion gives

    2−r=1.5310391363022942,
    J0=.2078911144515741,
    α=.15888268791574184, β=.2978503099406208,
    ε=.226899512145749,
    α−β²/(4ε)=.06113588549562704.

Therefore its stated `1.531 T≤.30D+.208L+W` follows, with T≥0. T225 supplies `W²≤(1+U²/8)D x`, where x is the **same normal residual R/b²** used by the complementary inverse. Young with slope Kδ then gives (267.2); it neither charges two independent residuals nor requires W≥0. The three conditional example rows reproduce δ=.5941550776,.5791787243,.4049924901 and L/D ceilings .4782996494,.4877779482,.6949325206, below their printed .479,.488,.696. Their denominators are positive.

### Actual consumers and scope boundaries

- S99i/B218 use k11,12 and tangent d25–47 (effective n26–48). The moment ceilings 1.45 and 1.40 imply a<.241 at d≥25; `.241²*25>1.45` checks the adverse endpoint. R310 gives Es>.862. The displayed direct virtual estimate is <.45, so G267's alternative is satisfied without promoting a virtual center to an actual bound.
- S99j/B220 treat tangent d24 (effective n25). They correctly split off a>.241 and use the exterior pressure clock first. G267 is used in the first row only conditionally on a≤.241, and subsequent cutoffs yield a<.233. I confirmed this interface is stated; this audit does not re-audit the eight metric/cubic rows.
- k9/10 are outside G267's numerical pressure aperture. G270 and S99n–u explicitly rebuild constants at the actual higher pressures. G267 supplies an algebraic template there, not its unchanged numerical `.208` coefficient. Those modified physical certificates remain with their assigned auditors.
- The `.50` positional gap in the third conditional G267 row concerns T213's complementary trace, not the angular shape multiplier λ. Its odd-gap/stabilization prerequisites must retain their separate meanings.

## 8. Repairs and remaining dependencies

No constant needs alteration in the checked claims. Recommended presentation repairs are substantive clarifications:

1. Label pointwise R271 (271.3) as pressure-independent and separately state the `.051` integrated bound's pressure restriction.
2. When reducing the effective ω/shape multiplier combination below a certified o, perform the reduction **after the Gauss integration**, using EG≥0. Do not claim monotonicity of the pointwise P term.
3. Give the two-moment Hermite majorant and ellipsoid argument, not an unexplained statement that a two-atom spectrum suffices.
4. Retain actual tangent d and padded m=d_pad−2 explicitly. Include p=0 and absent-group continuity cases.
5. State G267's a≤.241 and virtual-center alternative adjacent to every use; retain the d24 exterior-clock entry step.
6. The scalar shape bound does not supply compactness, positivity-contact existence, or odd Jacobi stability of a padded minimizer. Those remain separate global inputs.

The shared angular/shape mechanism is verified at this scope. Acceptance of each final contact exclusion still requires its own matrix floors, physical signs and same-field assembly.

## 9. Supplement: R220, moving multipliers R225–227, and the R229 pre-envelope

**Additional scope.** Audited the Codazzi `R227.md`/`R227.js`, not an h20 or later intersection version. The target use is k13,d16 (effective n17) in R229. Also audited the R220/R225/R226 angular refinements used at tie14. The result is affirmative, with one necessary scope clarification: R227's **pre-envelope** inequality is valid at the R229 pressure .27842<b<.28194 even though its introductory reference to “R225–226” could be read as importing b≤.2714. The proof below establishes the needed wider pre-envelope statement directly. Its later numerical radial envelopes do not automatically extend.

### 9.1 What follows from the prior lemmas, and what is new

R220's conclusion is not a direct substitution into R306's existing constant-C table. It requires its new variable-c minor certificate, its incoming actual-center bound, and its fresh radial-tail constants. Once those three are checked, its proof is exactly the previously verified two-atom/ground/R306 square-completion mechanism. R225 additionally requires the **two derivative corrections** for moving shape and Gauss multipliers. R226 and R227 additionally require the trace-constraint inequalities derived below. R226 itself returns to constant λ=1.17, so it has no moving-λ or moving-o derivative correction; R227 uses both corrections again. Thus these are valid refinements of the common mechanism, not unsupported extrapolations or consequences of the old numerical constants alone.

The exact original scripts are copied with hashes in `replays/spectral/shape-supplement.sha256`; their logs are `R220.shape.out`, `R225.shape.out`, `R226.shape.out`, `R227.shape.out`, with return codes in `shape-supplement-results.json`. `shape-supplement-checks.py/.out` independently checks R220's centers, gamma tails, final rational coefficients and R227's multiplier range/trade.

### 9.2 R220: retained negative angular energy and both radial payments

The ground identity contains `−K(χ−ν)²`. If ν≤.32,

    (χ−ν)² ≥ .12(χ−ν)−.0036 ≥ .12χ−.042.

Hence R220's pointwise coefficient `c(χ)=2.645+.12χ` yields constant C=2.687 after the ground step. There is no derivative of c: it is a coefficient of the nonnegative K in a pointwise bound, not a multiplier of an integrated zero identity. At fixed χ it is fixed in the S98zzy transfer. The additional clearings in R220.js implement exactly this cK change.

The pointwise tuple is λ=1.15, o=5.3335, with tangent slot cap 25 (off-axis multiplicity 23). For the d25 application, D≤.28 and the rank identity give .194<a<.221, .052<B<.060 and .969<t<.975. The incoming T≤.1872, L≤.93T and jθ≤4.8T imply actual m>.948 and ν<.32. I rechecked these with rational upper enclosures for all square roots; the squared-m margin is >.000916 and the ν numerator margin below .32(.948) is >.002508. The L-substitution in the numerator is increasing on the stated range, including the negative −.104L term.

R242's **general gamma-tail construction**, not its pressure-specific final theorem, applies using ε0=.049, J=3.24, k=13, λ0=.975/(2ε0), c=k/λ0 and A0=1.52. The differential inequality is valid because `Bp≤.025 t_pos+.737 a²` and `a²(25+.737)<.975c`. The prescribed exact 51-term exponential lower sum gives

    c1 < .000488541573811 < .000489,
    c2 < .000146363095293 < .000147.

Consequently the maximum tail bound used in both radial payments has Δ<.00055. Both payments remain present in R306.3. Direct exact substitution gives

    α=.03582225818183168,
    β=.3541963928571429, ε=.8968535714285715,
    α−β²/(4ε)=.000851364183723992,
    D coefficient=.5391972711166766,
    L coefficient=.1692944100538032.

This proves the stated .540D+.170L estimate from its actual incoming hypotheses. S99g invokes it only after obtaining the needed D/T and relative L bounds. The use in T230 at tangent d20 is explicitly **only the angular pair**: padding to 25 slots is legitimate; its changed C=2.69 covers actual ν≤.338 since `2.645+.12(.338)+.0036=2.68916`. Its changed ω=4.998, κ=.291 has `ω+κλ<5.3335`; the trade is performed on the integrated nonnegative G price, not on the pointwise P term.

### 9.3 Moving λ and o: both derivative terms and their signs

For a smooth λ(χ), apply the shape generator to a primitive whose derivative is λ. Integration with measure q dE gives

    E[λ(2L_α−χK)+(λ′/3)q|∇χ|²]=E[bλs³V].

From the divergence identity proved in §2, multiplication by o(χ) gives

    E[oP+W_o]=−E[oG],
    W_o=o′ Σ_i s∂_iχ[α_i Σ_j α_j² C_ijj−α_i²g_i].

The W_o sign is **plus**: it is the extra derivative of o in div_G(oW/q). The derivative of q^−1 is already inside P. Combining the identities shows why the pointwise target must be `(1−λ′/3)q|∇χ|²`. No derivative correction is absent.

For R225, λ=.49+1.08χ, o=5+.298λ, so the angular factor in the matrix becomes `9−3λ′=5.76` and `3o′/2=.48276`. The bracket in W_o is exactly t(Z−tR), so its singleton terms use only the same two moments. The displayed ΔB, ΔJ and ΔF are the direct expansion; all-distinct triples receive no W_o term. Its bare off-axis diagonal remains positive. The transfer and the old shape-matrix proof therefore apply with padded tangent cap19 (multiplicity17), not a new third node.

The constant trade is the exact square completion

    2.549975+.27χ−(χ−ν)²
      ≤2.549975+.27ν+.27²/4
      =2.5682+.27ν.

The R306 radial envelope with κ=.298 is valid on b≤.2714, a≤b, using λ≤1.57. This gives hχ=.60 for d≤19 and .585 for d≤18. It justifies the tie14 d18 use without borrowing the d25 incoming hypotheses of R220.

### 9.4 Trace constraints R226 and R227, without losing two-atom compression

Use the off-axis variables of R226, with F=z·y, Δ=(z²−wz)·y, M=Σz, w=Σz³, W=|y|²−F². The exact ingredients are

    M≥1/w,
    (e−Mz)·(z²−wz)=1−Mw,
    |z²−wz|²≤w²(M−1/w).

The last follows termwise from z²≤z. For R226's 16 off-axis slots, putting r_M=M−1/w≥0 gives

    |e−Mz−(4/w)(z²−wz)|²
      ≤16−M²+24r_M≤15+22r_M.

Pair this vector with y−Fz and use Young with coefficient11. The 22r_M/11 term cancels the favorable 2r_M exactly, proving

    2wF e·y≥2F²+8FΔ−(15/11)wF²−11wW.

For R227's 15 off-axis slots instead use the **plus** (6/w)(z²−wz). Its squared norm is at most `15−M²+24r_M≤14+22r_M`. Young with coefficient15 leaves a nonnegative `(2−22/15)wr_M F²` that may be discarded. Thus

    2wF e·y≥2F²−12FΔ−(14/15)wF²−15wW.

This proves the reversal of skew used in R227; taking an unsupported absolute value is unnecessary.

The Codazzi trace is exactly `u+h e·y=s t X_i`. Young on this identity yields the stated traced square for η=1/50000 or1/25000. Summing over singleton i charges **only** ηq|X|². There is no duplication of X_i² and no new independent trace moment. The trace identity is used before the ellipsoid relaxation; the relaxed two-atom derivative does not need to preserve that original trace. The resulting couplings still involve F and Σz²y only. In R226 the F² coefficient becomes `2+(18/11)w`, while in R227 it becomes `2+(391/15)w`; these follow by substituting Δ and W, and agree with the scripts.

The revised off-axis intercepts are positive throughout the physical chart. For R226, t≤.30 gives an old lower bound >3.46 versus trace loss≤2.75; t>.30 gives >.94 versus loss<.014. For R227, the low-t expression is valid because `λ(2t−3χ)≥λ(2t−3)≥1.311(2t−3)`; the apparently positive use of the upper λ bound is part of this **negative combined factor**. On t≤.25, w≤.96 leaves a margin at least3.606−3.60; if w>.96, χ>.87 makes c's extra square sufficient. The t≥.25 bound is also positive. Thus the same ellipsoid proof applies after the trace modification.

At t=0 the undivided trace identity makes the cross term vanish, so no division by a zero curvature is required; at h=0 use the original block or continuity. The diagonal congruences `diag(1,Z,Z)` in R226/R227 have Z>0 everywhere, and the remaining removed factors 1+u², 1+m y² are positive. They preserve inertia exactly.

For the global error conversion, the support equation and shell identity give

    a²E[q|X|²]=(1−B−Λ)D+x−(1−B)Λ−E|∇p|²−v≤D+x.

Here x is V231's shell coefficient, **not χ**, and all discarded quantities have the required signs in the positive-contact setting. This verifies the additive trace debit used downstream. It must remain visible when divided by 4ωA_*b².

### 9.5 R227 pre-envelope at the actual R229 pressure, and the precise trade

For d≤16, χ,ν≥1/4. R227 uses

    λ=1.24+.98(χ−.45)−3.42(χ−.45)²,
    o=5+.293λ,  c=2.5131+(χ−.28)²,  η=.00004.

On χ∈[1/4,1], exact extrema give `.74445≤λ≤1.310204678363<1.311`. Its derivative is retained in both the shape term `9−3λ′` and Gauss term `3o′/2=.4395λ′`; these are exactly the polynomial quantities in R227.js.

The retained ground square pays c with

    C=2.514                            if ν≤.28,
    C=2.514+1.44(ν−.28)               if ν>.28.

For the first case maximize `c−(χ−ν)²` at χ=1/4 and ν=1/4; it is2.514. For the second, maximize in χ at1; the gap below the stated C is `.0009+(ν−.28)²≥0`. This proves the advertised piecewise C without assuming ν≤.28.

Crucially the pointwise matrix proof, both differentiated identities, the trace debit and this retained-square argument contain **no pressure ceiling**. They prove, for any b>0 in the same smooth convex contact setting, any L0,

    Q(f)+(2−bL0)Ef²
      ≤C EK−5EG + ηE[q|X|²]
        +bE[s²(sχ−L0)(χ−ν)²
             +λs³(1−.293s/b)V].

The b≤.2714 phrase is needed only for the subsequently quoted radial numerical envelope, not for this pre-envelope formula. This explicit formulation repairs the scope ambiguity in the opening “Assume R225–226”.

R229 takes L0=2.2 and actual b<.28194, so `2−2.2b>1.379732>1.379`. Its proposed trade to ω=4.98, κ=.308 is valid **pointwise in the already integrated G/V price**:

    [−4.98G−.308λG]−[−5G−.293λG]
       =(.02−.015λ)G≥.000335G≥0.

No multiplier is redifferentiated and no λ′ or o′ term is altered. This is exactly the required direction for an upper bound. It also explains why one must not attempt to trade the pointwise P term directly. The R229 constants C_ang in its three rows dominate the corresponding C(ν_plus). The later small-s and covariance/tail envelopes of R229 are separate physical inequalities; this supplement supplies their valid pre-envelope input and pressure trade, not an alternative proof of all R229 physical signs.

### 9.6 Completed exact replay ledger

All four new scripts completed successfully, run serially; no altered arithmetic or optimized substitute was used. The fresh whole-chart minima are:

| Original script | Cleared minor bidegrees | Minimum controls |
|---|---|---|
| R220.js | (12,12), (18,22), (24,24) | 1.615; 7.824675; .430484732786208 |
| R225.js | (12,12), (24,28), (36,36) | 1.249975; 4.687312501875; .24453226588331 |
| R226.js | (12,12), (26,28), (40,30) | 1.6145; 1095.105663; 18431.038994744187 |
| R227.js | (18,18), (44,40), (70,54) | 2.286834601716666; 3613.4993380267842; 1942307.54760082 |

R227 covered the full [0,1]×[0,.206] chart with all seven by five stated rectangles. Its original run took 415.756 seconds; all three minima agree with the published lower floors. The exact BigInt comparisons precede decimal display; last-digit floating display is immaterial to positivity. Hash verification passed for every copied original. No additional spectral or stabilization premise has been supplied by these angular certificates.

**Supplement conclusion:** R220/R225/R226 are valid at their stated tie14 interfaces after the new certificates and corrections just audited. R227 supplies a valid d≤16 pre-envelope for R229 at the k13 pressure, with the pressure-independent formulation and post-identity price trade proved above. The scope clarification should be made explicit in any assembled manuscript. No remaining numerical source gap exists in these four minor certificates.

# Independent odd-spectrum audit — 17 December 2026

**Verdict.** The proofs of T214, T222 and T222a–h are valid under their stated smooth, compact, origin-symmetric, convex, stationary, ordinarily even-stable hypotheses. I reconstructed the variational and scalar implications before consulting consumer summaries, and replayed all ten original exact scripts successfully. I also audited and replayed T212 and S99o0, because the actual final consumer ranges use those inputs. T213's shifted projection mechanism is valid and requires no simultaneous diagonalization. No theorem-level spectral gap was found. This is a mathematical/source audit and exact certificate replay, not formal verification or a proof of the global Gaussian claim.

The distinction between the physical dimension and the artificial curvature-list length is essential. Throughout this report **n is essential ambient dimension, d=n−1 is actual tangent dimension, and D is only the padded curvature-list length**. The claimed odd eigenvalue is λ_(n+1)=λ_(d+2), not λ_(D+2). The pressure is b, not any of these dimension variables. Several consumers use D for a curvature excess; that is a different scalar.

## 1. Originals and replay evidence

Source snapshot: `base-edition`, in the parent's `src/` copy. Byte copies of the 12 scripts and SHA-256 manifest are in `../replays/spectral/`. `original-scripts.sha256`, `replay-results.json`, `additional-results.json`, and each `*.replay.out` give the exact executable versions, return codes, and complete output. Runs were serial, with BLAS/OpenMP/Accelerate thread limits set to one. No original files were changed.

The scripts were read before execution. Their objects are exact rational polynomials, not floating-point approximations. NumPy uses `dtype=object`, so its tensor products use Python integer arithmetic without fixed-width overflow. For a power X^i on [l,r], the Bernstein control of degree N is

    Σ_{q≤min(i,j)} binom(i,q) l^(i−q) (r−l)^q binom(j,q)/binom(N,q).

Writing l=a/m and r−l=b/m and multiplying by `f*m^degree`, where f is the lcm of the binomial denominators, gives exactly `mat()` in each script. Tensorizing preserves this identity. `clear_denoms()` has a positive common denominator, and all comparisons are made on exact coefficients before printing. The printed `int()` truncation is therefore harmless: every relevant bound was first proved positive. For fixed-D variants, the nominal `[15,47]` first coordinate in the helper is a **degree-zero dummy** after `d=K(D)`; it is not an erroneous extension of the physical or padded dimension interval.

All published controls reproduced. Compact replay ledger:

| Script | Verified pressure b | Padded D / actual d range | Odd gap σ in λ_(d+2)>1+σ | Smallest reported control* |
|---|---|---|---|---:|
| T214 | [0,.38] | actual 1≤d≤47; padded 47 | .5 | 694892 ×10^−12 (geometric); discriminant 3072384 ×10^−12 |
| T222, row 1 | [.25,.282] | 1≤d≤32 | .588 | 3664 ×10^−9 |
| T222, row 2 | [.25,.320] | 1≤d≤35 | .565 | 3023 ×10^−9 |
| T222a | [.25,.341] | 1≤d≤27 | .580 | 9083 ×10^−9 |
| T222b | [.25,.341] | 1≤d≤34 | .565 | 3569 ×10^−9 |
| T222c | [.25,.2714] | D=21,20,18,16, d≤D | .654,.660,.671,.682 | 4021 ×10^−9 across all four rows |
| T222d | [.27842,.28194] | d≤15 | .690 | 2432 ×10^−9 |
| T222e | [.27842,.3074] | 9≤D≤21, d≤D | .778−.006D | 1328 ×10^−9 |
| T222f | [.27842,.282] | 21≤D≤24, d≤D | .774−.006D | 6872 ×10^−9 |
| T222g | [.27842,.3074] | 21≤D≤24, d≤D | .774−.006D | 5195 ×10^−9 |
| T222h | [.28985,.29381] | d≤15 | .69325 | 2121 ×10^−9 |
| T212 | [.25,.27] | actual 15≤d≤47 | .772−.00575d | 1147 ×10^−9 |
| S99o0 | [.3176,.341] | D=20,19,16,14, d≤D | .650,.660,.678,.684 | 1569 ×10^−9 across all four rows |

*These differently scaled polynomial controls are sign evidence, not invariant geometric margins.

T214's four geometric polynomials cover the full closed rectangles stated in §4: two h pieces for each high-curvature endpoint, the single `k=.38 h z` arm, and all six pieces for `k=.38h+(1−.38h)z`. The latter two arms exactly cover 0≤k≤1. T222/a–g use the high branch's two h pieces and all 15×6 low-branch pieces. T222h uses four and 24×8 respectively. T212 uses two and 12×5. The continuous-D scripts e/f/g retain D as a polynomial variable on their entire stated real interval; there is no interpolation from integer dimension samples. Their mathematical applications require integer D to append zero slots.

`conditions.py` / `conditions.out` independently check the additional elementary parameter conditions in exact fractions: j>b1/(10−b1), the uniform radius-moment inequality, ρ>1, a>1/2, positive H, α, C, B, ε, 0<σ<1, 1−α>a, and b1 H<1/2. For the quadratic parameter polynomials the endpoint/vertex minimum over the entire D interval is used. Thus the certificate denominators and the monotonicity/concavity arguments have the required signs, not merely positive final output.

## 2. Analytic reconstruction

Use outward shape A=dν≥0, support u=Y·ν, X=Y−uν, t=|Y|², q=tr(A²), and H_geom=tr A=u−b. Let L=−Δ+X·∇ be the nonnegative Gaussian drift. Direct differentiation gives

    ∇u=AX,  LY=Y−bν,  Lν=qν,
    Lt/2=t−d−bu,  Ric_Gaussian=I−bA−A².

The signs follow from `RicΣ=H_geom A−A²` and `HessΣ(|Y|²/2)=I−uA`; Codazzi gives `Δν=∇H_geom−qν`. These identities use actual d. They require neither a pressure contact nor a spare Gaussian factor.

Let λ=1+σ and m=1−σ. If at least d+2 odd modes have eigenvalue ≤λ, select f in that span with Ef²=1 such that

    V=h∇f+(ρ/4)fν,   EV=0.

This imposes at most n=d+1 linear conditions on d+2 coefficients. V's ambient components are even under the antipodal map, so ordinary even mean-zero stability applies componentwise. Set g=(λ−L)f and e=Efg≥0. Then E|∇f|²=λ−e. The exact identities for the stability form are

    Q(h∇f)=−E h²∇f·∇g
       +E[(|∇h|²−m h²−q h²)I+h²(2A²+bA)](∇f,∇f),
    Q(fν)=σ−e,
    2 Q(h∇f,(ρ/4)fν)=−ρ E h A(∇f,∇f).

The second A² comes from ambient differentiation of a tangent field; it must not be omitted. The cross term follows by applying L−1−q directly to fν. The product rule for h produces exactly |∇h|²|∇f|² after integration. The max defining h is Lipschitz; Sobolev approximation permits the same test. Across its seam there is no differentiated branch indicator or extra interface term.

Insert the pointwise matrix inequality (214.1)/(212.1), weakened from P to P_d=P−B(D−d) if needed. Young's inequality absorbs

    −(h²−C)∇f·∇g−ω(h²−C)²|∇f|² ≤ |∇g|²/(4ω).

This gives precisely (214.2). For each low eigenvalue θ, its remaining error is bounded by e times

    max_θ {θ(λ−θ)/(4ω)−Cθ} ≤ (λ−4ω C)²/(16ω).

No lower bound on the first odd eigenvalue was used.

### Moment estimate and dimension cancellation

Pairing Lt/2 with f² and fg gives

    Etf²=d+bEuf²+2E f X·∇f,
    Etfg=de+E f(bug+X·∇g)+E g X·∇f.

Also `Et|∇f|²=σEtf²+d+bEuf²−Etfg`. Tangent and normal vectors are orthogonal, so Cauchy gives

    Etf²−d ≤ sqrt((b1²+4λ)Etf²).

The explicit drift test implies Etf²<d+22 for T212/T222, or <d+21 for T214. The inequalities 10u≤t+25 and 14u≤t+49 follow from u≤√t. Solving the corresponding inequality for bEuf² produces the stated j bound. Its right side is nonnegative; replacing the exact coefficient by the larger j is therefore legitimate even if E fX·∇f is negative.

For T222, spectral calculus gives `Eg²≤λe` and `E|∇g|²≤λ²e/4`. The mixed normal/tangent pairing is bounded by

    sqrt((d+22)(λ²/4+b1²λ)e).

Complete the other pairing against αE|X|²|∇f|². Since

    E(2s f−g)² ≤ 4s²−(4s−λ)e,   s=σ+jλ,

the resulting bound on ET|∇f|² is exactly the one displayed in T222. The coefficient of e contains `P_d−Bd=P−BD`. The constant differs from the D-dimensional expression by `−Bλj(D−d)≤0`, and the square-root coefficient only decreases. This proves that the artificial curvature-list padding does not change the spectral count or impose a false geometric dimension.

T214 uses the slightly sharper joint bound `E(|∇g|²+b²g²)≤(λ+b1²)² e/4`; it has the same cancellation. Its exact signs W>0, F<0 and −4FW−c²>0 imply F+c√e−We<0 for all e≥0. In T222 the constructed P gives constant −ε, and `4εW#−16ωG c²>0`, with W#>0, gives the same contradiction. This includes e=0.

### Pointwise matrix estimate

Here **p must mean the operator norm/maximal principal curvature** of A; q remains the squared Frobenius norm. Appending D−d zero eigenvalues and fixing one maximal eigenvalue p gives

    q ≥ H_geom²/D + D(p−H_geom/D)²/(D−1).

This is valid even when d=1, since D>1 in every certificate. It is not an estimate on a different hypersurface.

On the constant h face, θ≤u−b≤R−b and q≥θ² imply every angular eigenvalue is nonnegative because ρ≥1. Convexity gives u≥b. The remaining cap inequalities are exactly those replayed.

On the moving face, k=uh≤1 and the chosen coordinates give h²|X|²=Z/a² (or Z in T214's convention). Direct differentiation yields the stated gradient bound. The least angular eigenvalue is bounded by the lesser endpoint of the concave quadratic in θ, namely q+min(0,(ρR−b)p−2p²).

On the high branch the combined bound is concave in p, because D/(D−1)−2<0 and the gradient term has nonpositive quadratic coefficient. Its endpoints are the low branch and p=H_geom. The latter exists only for k≥(ρ+bh)/2≥1/2. In T214 its dependence on b is concave, so checking b=0,.38 suffices. In T222 the exact endpoint angular term is

    (ρ−k)(k−bh)
      =(ρ−1)(1−bh)+(1−k)[k−bh−(ρ−1)].

Use b1 in the unfavorable angular terms and b0 in the gradient square. The square's inner quantity is positive since k≥1/2>b0H. It is increasing convex in k and positive convex in h; with 2a−1>0 the bracket is separately concave, so its four corner values suffice. Finally h²T≥1 follows from 1−α>a and the weighted square inequality. This produces precisely the high polynomial in the scripts.

On the low branch the completed-square denominator is positive because a>w. For the broad T222 window,

    (k−bh)² ≥ (k−b1h)²−(b1−b0)²h²,
    0≤k−bh≤k−b0h.

If k<b1h the first lower bound is nonpositive; otherwise it follows by monotonicity. The actual support condition k≥b0h is encoded by k=b0h+(1−b0h)z, 0≤z≤1. Multiplication by the positive denominators gives exactly the low polynomial. h=0 is an artificial boundary at infinite radius; every actual compact point has h>0, and the closed certificates prove the required estimates all the way to that limit. No tiny missing support strip was found.

## 3. Passing the odd gap to the actual position residual

T213 is sound. With Σ=Y*Y, F=Y*ν=EA+bN and N=ν*ν, the position plane has Gram −(bF+σΣ) for L−1−σ. It is a negative n-plane, and λ_(n+1)>1+σ makes its form-orthogonal complement positive. Subtracting the form projection proves (213.1). The Euclidean least-squares position residual is different, and its loss is exactly the C=N−FΣ^−1F term in (213.2), not zero in general.

Expanding the two regressions yields (213.3) without commuting any matrices. In particular `R≥σ C` and `Z−MP^−1M≤(1+1/σ)R` follow. Compactness gives attainment of λ_perp, so the strict lower bound in (213.2) is justified. The argument gives no stand-alone first-odd-mode lower bound. At b>0, the position plane's form for L−1 is −bF<0, so there are exactly n eigenvalues below 1; T214 excludes the rest through 3/2. At b=0 the coordinates have eigenvalue 1.

## 4. Actual k=9–16 domains and consumers

The pressure windows from R216, and B158 for the last two, are:

| k | Effective n needing exclusion | Actual tangent d | Pressure bounds used |
|---:|---|---|---|
| 9 | 10–48 | 9–47 | (.33492,.34098) |
| 10 | 11–48 | 10–47 | (.31766,.32285) |
| 11 | 12–48 | 11–47 | (.30281,.30731) |
| 12 | 13–48 | 12–47 | (.28985,.29381) |
| 13 | 14–48 | 13–47 | (.27842,.28194) |
| 14 | 15–48 | 14–47 | (.26824,.27140) |
| 15 | 16–48 | 15–47 | (.25910,.26195) |
| 16 | 17–48 | 16–47 | (.25083684,.25341739) |

I checked containment of these windows in the spectral rectangles, rather than rerunning the separate chi-quantile/positive-contact proof. That external interface remains with its assigned auditors. The following are **available justified spectral choices**, with exact conversion n=d+1. A consumer may deliberately use a weaker valid gap.

- **k=9,10:** S99o0 gives .684 through d14 (n15), .678 through d16 (n17), .660 through d19 (n20), and .650 through d20 (n21). T222a gives .580 through d27 (n28), T222b .565 through d34 (n35), and T214 .500 through d47 (n48). The base T222 upper pressure .320 **does not cover all k=10, or k=9**. The final sources correctly use S99o0/T222a/b. B223 uses a/b's .565 on d23–34 and T214 above; B225/S99m/S99n use .580 on their d≤22 cases. B231/S99o and B233/S99p use .660 on d≤19. S99q uses .678 at k9,d16 but .660 at k10,d17, correctly. S99s uses .678 at d15,16; S99u uses .684 at k9,d14 and .678 at k10,d15. S99w/R234/R333 use .684 only with d≤14. B237 at n10 uses an inherited fixed-dimension profile, not a stronger spectral lemma.
- **k=11,12:** T222e can use D=max(9,d) through d21; T222g uses D=max(21,d) through d24. For d25–35 T222's .565 row covers both pressure windows; T214 covers d36–47. The bottom-band T236 uses D=14, σ=.694, covering k11,d11–13 and k12,d12–14. R233/T238 use .694 at k11,d14, but the specially strengthened T222h .69325 at k12,d15. R232's low-excess rows derive d≤17 and use T222e at D17, σ=.676; the other rows have d≤23 and use T222g at D23, σ=.636. These are not .676 bounds over all d≤23.
- **k=13:** T222d gives .690 for d13–15. R229 at d16 correctly uses T222e σ=.682. R230's first excess regime derives d≤18 and uses T222e with D18, σ=.670. Its other regime has d≤24 and uses T222f D24, σ=.630. T222g could replace f there, but no replacement is needed. For d25–32 T222 gives .588; for d33–35 .565; T214 covers d36–47. R219 explicitly uses .565 through d35 and .500 thereafter, which is valid though weaker in some ranges.
- **k=14:** T222c's .682 applies to d14–16 (B235/V241); .671 to d17–18 (B232/T234 and B229/V239); .660 to d19–20 (B227 and B226/T230); .654 to d21 (B224). T222's .588 covers d22–32; .565 is available through d35 and T214 .500 through d47. The upper-band consumers sometimes use .500 already for d≥33, legitimately.
- **k=15,16:** T212 applies over every actual d here, with σ=.772−.00575d≥.50175. T215 explicitly uses this variable gap in the k15 argument; T213's n16–20 example safely uses its minimum .66275. T214 supplies the common .500 alternative. This audit does not certify every older specialized R-series spectral argument used by the earliest k16 packages; it establishes the listed uniform spectral inputs and their domains.

The small-excess changes in R230/R232 are legitimate conditional dimension improvements, not unjustified selection of the best D. Their displayed rank identity gives, respectively, `19(.2389)²+.27842(.2389)>1.145`, and `18a0²+l a0>1+D_plus` in both row-I cases. These force the smaller physical d before applying the better odd gap. The analytic antecedents producing the stated a0/excess ranges belong to the respective physical-comparison audits.

## 5. Stabilization boundary and recommended corrections

The T214/T222/T212/S99o0 gaps require only ordinary even mean-zero stability on the actual compact boundary. T213 is then a spectral consequence. **Zero-slot padding is not Gaussian product stabilization.** Nothing in these proofs licenses a spare-line odd Jacobi test for a fixed-ambient minimizer.

Some downstream packages explicitly use such tests: B227, B226/T230, B232/T234, B235, B238, B239/R229, B240/R230, B242, B244/R232, B245 and B247. Their justification must be the separately established genuine dimension-free minimizing core whose Gaussian product remains minimizing. I have not proved that global attainment/stabilization premise here. Other k9/k10 packages (S99n–u) explicitly use ordinary parity forms and need no spare line. A single statement that 'the odd gap follows by stabilization' would blur two different arguments and should be avoided.

Recommended manuscript clarifications, with no change to the certified bounds:

1. Define p=λ_max(A)=||A||_op explicitly; q=tr(A²). Use a separate symbol, such as D_pad, for the padded length throughout this lemma.
2. State the weighted Bochner identities and the ambient extra A²/cross-term sign, as reconstructed above. Do not refer only to a chain of R-numbered notes.
3. Include the exact identity P_d−Bd=P−BD and favorable constant correction. They are the reason the fixed-D certificate covers all smaller physical dimensions.
4. State the pressure-window restrictions next to every strengthened σ. In particular T222 alone does not supply the high-pressure k9/k10 inputs, and T222h changes H from .3775 to .3795.
5. Distinguish the post-position odd spectral index from the position-orthogonal Rayleigh bound. The latter needs T213's residual correction unless the shifted frame itself is used.
6. Preserve the whole exact script and subdivision ledger with the theorem. These are full polynomial inequalities, including the zero-radius-limit and seam faces, not samples or an empirical dimension sweep.

**Outstanding outside this assignment:** regularity/compactness/convexity and ordinary even stability of the chosen winner; the actual pressure-contact windows and effective-dimension cap; product stabilization when a downstream odd Jacobi test is used; all non-spectral physical sign and selector arguments. No conclusion about the entire prescribed-dimensional theorem follows from this report alone.

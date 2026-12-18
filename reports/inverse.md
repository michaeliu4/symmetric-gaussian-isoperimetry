# Independent audit of the inverse moment and metric Gram interfaces

Date: 2026-12-17. Owned continuation of the cap audit. This report concerns the shared analytic foundations in R193, R245 and R296, their spectral input, and their relation to T134. Other reviewers own the final band selectors and R194a. No source proof or accepted claim was changed.

## Verdict and version correction

**The corrected inverse spectral-moment and Euclidean Gram interfaces are valid under their stated geometric and moment hypotheses.** The noncommuting matrix identities, inverse tangents, scalar spectral chord, and all Gram-floor/cap constants needed here have been independently reconstructed. The pressure coefficient `.930` in R296 and the `.929` lower rounding in R193 are valid. R296's normal trace argument also checks, with stronger numerical slack than printed.

This does **not** verify the complete R193 integrated selector or the entire R296 translated-square bootstrap. Their upstream bounds on the moments and their later scalar cases remain separate inputs. In particular, the cap-48 and rank-16 regression validation limits in `cap.md` remain in force.

**A real source-version issue:**

- `src/R193.md` incorporates the correction in `R193a.md` and `R300.md`.
- `src/R193-COMPLEMENTARY-INVERSE-MOMENT-K16.md` still contains the original insufficient citation to a floor on `Sym(SF^{-1})` after (193.3).
- The pressure inverse tangent contains **`SM^{-1}`**, not `SF^{-1}`. Use corrected `R193.md`, or apply R193a/R300 explicitly when retaining the older alias. No numerical coefficient needs changing.
- `R245-HERMITIAN-SQUARE.md` is the applicable R245. `R245-dual.md` is an unrelated later selector. Likewise `R193-replay.py` belongs to the older R193–194 pressure-transfer package, not to the inverse-moment note, and is not a verifier for (193.3)–(193.5).

## 1. Geometric and notation premises

Throughout this report use

`M=EA`, `N=Eννᵀ`, `F=M+bN=Exνᵀ`, `P=I−N`, `Σ=Exxᵀ=P+bF`, `Z=EA²`,

where `E` is Gaussian boundary probability on a smooth compact centrally symmetric convex stationary core, `H=u−b`, `u=x·ν`, `a=1/Eu`, and `b>0`. The mean shape matrix and normal matrix are positive definite on the essential factor. Here `M` is **not** R296's scaled matrix `F/a`; it is R296's `M0`. Write `B=ab` in the R193 convention; R296 calls this scalar `δ` and uses its symbol `B` for `b/a`.

Weighted integration by parts supplies the exact identities for `F` and `Σ`. The full position/normal Gram matrix is positive semidefinite. Define

`Rmat=Z−N+bNF^{-1}N`, `R=tr Rmat`, `Umat=Z−MP^{-1}M`,

`Λ=1−ab−tr Z`, `V_A=E|A−aΠ|²`, `bT=E tr[A(A−aΠ)²]`.

The nonnegative normal defect `Rmat` and the stronger comparison with `Umat` are spectral assertions, not consequences of arbitrary positive matrices. Their proof and the applicable spectral hypotheses are made explicit in §4 below. When only the pressure inverse is used, positivity of `Rmat` suffices; the stronger odd-gap factor is unnecessary.

## 2. R245: the Gram interval controls symmetric parts in the Euclidean metric

The position/normal Schur complement is exactly

`0≤Σ−FN^{-1}F = I−N−bM−MN^{-1}M`

` = I−(2+b)M−(N−M)N^{-1}(N−M)`.

Thus `M≤I/(2+b)`. This is an ordinary Euclidean operator inequality; no simultaneous diagonalization has been used.

In the first coordinates set `D=M^{-1/2}NM^{-1/2}`, `J=M^{-1}`. If `M≥mI` and `N≤cF`, `bc<1`, the same Gram inequality becomes

`L:=D+D^{-1}+bI ≤ J ≤ U:=I/m`, `D≤cI/(1−bc)`.

In the second coordinates set `D=F^{-1/2}NF^{-1/2}`, `J=F^{-1}`. It becomes

`L:=D+D^{-1}−bI ≤ J ≤ U:=(I−bD)/m`, `D≤cI`.

All of `L,U,W` below are functions of `D`; only `J` need not commute. For `K=J−L`, `0≤K≤U−L`, and real `r>0`, the exact difference of squares gives

`Sym(WK)=[(W+rI)K(W+rI)−(W−rI)K(W−rI)]/(4r)`.

Dropping the positive square and increasing `K` in the negative square proves

`Sym(WJ) ≥ [L(W+rI)²−U(W−rI)²]/(4r)`.

For first coordinates, congruence by `M^{-1/2}` maps `Sym(NM^{-1})−mI` exactly to `Sym((D−mI)J)`. For second coordinates, the analogous congruence by `F^{-1/2}` maps `Sym(NF^{-1})−mI` to the same expression. The upper cap uses `W=A I−D`. This confirms the metric and orientation of R245: an eigenvalue floor on the similar symmetric matrix alone would not prove a Euclidean symmetric-part floor, but this square argument does.

### Independent scalar checks

With `W=D−mI` and `r=4m`, put `z=D/m`. The first-coordinate sufficient polynomial is

`(1+m²z²+bmz)(z+3)²−z(z−5)²`

`=(z−1)²(9−z)+(m²z²+bmz)(z+3)²`.

It is nonnegative for `0≤z≤9`. The actual k16 aperture has the safe outward bound

`z≤.73/[.477·.25·(1−.73·.25342)] <7.512<9`.

For R296, `m=.47b`, `c=1`, `.2591≤b≤.262` give

`z≤1/[.47·.2591·(1−.262)] <11.128`.

Here use R245's `r=4.70m` quartic. Its worst lower parameters are `m=.10362`, `b=.22`, smaller than the R296 values. On the two intervals `[0,1.10]` and `[1.10,14.65]`, the rational substitution `z=(lo+hi t)/(1+t)` and clearing `(1+t)^4` give minimum coefficients **`.64108525290496`**, independently reproduced. Thus the R296 extension is valid without extending any k16 pressure assertion. The enlarged R300 quartic at `m=.1217,b=.2591,z≤16.20` also passes, with minimum **`.976062835456`**.

The three R245 upper-cap rows pass independently as well. Their two interval minima are:

| cap | first interval | second interval |
|---|---:|---:|
| .742 | .0001902118176 | .0000331776 |
| 1.183 | .001119822237998 | .001119822237998 |
| 1.067 | .00010558991465472 | .00008510736 |

These checks are exact rational coefficient signs on full intervals, not samples of matrix eigenframes.

## 3. R193: the corrected pressure inverse and the complementary inverse

Let `C=M^{-1/2}ZM^{-1/2}` and

`K(Z)=M^{1/2}C(I−bC)^{-1}M^{1/2}`

` = [M(M−bZ)^{-1}M−M]/b`.

The required positivity `M−bZ>0` follows from `Z≤cM`, `bc<1`; it holds in both numerical bands here. Put `Z0=Z−Rmat=N−bNF^{-1}N`. The parallel-sum identities are

`Z0=MF^{-1}N=NF^{-1}M`, `M−bZ0=MF^{-1}M`, `K(Z0)=N`.

The inverse tangent yields the **ordered matrix inequality**

`K(Z)−N ≥ F M^{-1} Rmat M^{-1} F`

` = (I+bNM^{-1}) Rmat (I+bM^{-1}N)`.

To verify the direction, apply

`E^{-1}−D^{-1}−D^{-1}(D−E)D^{-1}`

`=D^{-1}(D−E)E^{-1}(D−E)D^{-1} ≥0`

to `D=M−bZ0`, `E=M−bZ`. This also verifies that no commutation is needed. If `Sym(NM^{-1})≥rI`, ordinary scalar Cauchy gives

`|(I+bNM^{-1})v|≥(1+br)|v|`.

Consequently

`tr(K(Z)−N)≥(1+br)²R`.

A bound on `Sym(NF^{-1})` would not give this conclusion by the cited argument. This is the substantive content of R193a/R300, and it is valid.

### Exact spectral-moment identities

Diagonalize `C`, with eigenvalues `c_i`; write `m_i=e_iᵀMe_i`, set `v_i=c_i/b`, and assign the unnormalized positive mass `bm_i` to `v_i`. Denote integration by `I`. With `λ=b²`, `y=a/b`, `B=ab`, `L=Λ/λ`,

`I(1)=(1−B)/y`, `I(v−y)=−Λ`,

`I((v−y)²)=(1/b)tr M(C−aI)²≤T`.

The last inequality is the Schur complement of the matrix moments of `A^{1/2}` and `A^{3/2}`: `E tr A³≥tr(ZM^{-1}Z)`. It is not an entrywise claim.

Define `Φ=I((v−y)²/(1−λv))`. Polynomial division gives the **exact trace identity**

`λΦ=Λ+(1−B)²tr(K(Z)−N)`.

For example it follows by integrating

`b(C−aI)²/(I−bC)=(1−ab)²C/(I−bC)−C+ba²I`

and using `tr M=(1−B)/a`, `tr N=1`, `tr Z=1−B−Λ`.

The Gram floor now proves

`L+(1−B)²(1+br)²R/λ ≤ Φ ≤ T/(1−bc)`.

For k16, R245 gives `r=.477b`, safely relaxed to `.465b`. In R193's aperture the coefficient is at least

`(1−.25342²·.98614)²(1+.465·.25²)² = .9290845917… > .929`.

For R296, `r=.47b` and `a<.240` give

`(1−.240·.262)²(1+.47·.2591²)² = .9344864713… > .930`.

Thus the two retained inverse-pressure coefficients check independently.

### Complementary identity and the shared defect

Direct expansion gives

`V_A = I((v−y)²/v) + a² tr(P−MZ^{-1}M)`.

At `Zbar=MP^{-1}M`, the inverse tangent gives

`0≤P−MZ^{-1}M≤PM^{-1} Umat M^{-1}P`.

If `Umat≤κ Rmat`, this yields

`a² tr(P−MZ^{-1}M)≤a²κ ||PM^{-1}||² R`.

**Useful simplification:** `||PM^{-1}||≤1/m` follows already from `0<P≤I` and `M≥mI`. The additional floor on `Sym(MP^{-1})` cited in R193 is sufficient but unnecessary for this particular norm estimate. At `m=.477b`, the bound is exactly `(y/.477)²κR`.

This complementary cost and the pressure-inverse gain use the **same R**. They may be combined algebraically as in (193.5); they are not independent reserves that can each be spent twice.

For `g≤v≤h`, `λh<1`, the rational chord satisfies

`[1−(1−λg)(1−λh)/(1−λv)]/(λgh)−1/v`

`=(v−g)(h−v)/(ghv(1−λv))≥0`.

This identity was independently checked symbolically. Integrate it against `(v−y)²`, use `I((v−y)²)≤T` and the lower bound on `Φ`, and then add the complementary cost. With `g=.486`, `h=.73/b`, `κ=2+d/16`, `da²<1.318`, this gives exactly R193 (193.5):

`V_A/T ≤ [1−(1−λg)(1−.73b)(ell+eta rN)]/(.73bg)`

`             +(2λy²+1.318/16)rN/.477²`,

where `ell=L/T` and `rN=R/(λT)`. The lower endpoint `C≥gbI` follows from `Z≥MP^{-1}M` and the separately supplied `M≥gbP`. All denominators are positive. This establishes the inverse-moment interface, conditional on those moment floors and the spectral comparison in §4.

## 4. Why the spectral defect controls the whole tangent regression

Here is an independent derivation of the matrix application in S98zzv, rather than an appeal to its conclusion. Let `Uop=Lodd−I` on odd scalar functions and suppose its first `n` eigenvalues are negative and its next eigenvalue is at least `σ>0`. The position plane is strictly negative because

`E x Uop xᵀ=−bF<0`.

It therefore projects isomorphically onto the first `n` odd modes. For each fixed vector `e`, choose `w` so that `h=e·ν+w·x` is orthogonal to those modes. Then

`E h Uop h ≥ σ E h²`.

The quadratic form on the left, maximized over all `w`, is `eᵀRmat e`, because its normal, cross and position blocks are `Z−N`, `−bN`, `−bF`. The norm on the right, minimized independently over all `w`, is `eᵀCνe`, where

`Cν=N−FΣ^{-1}F`.

Hence `Rmat≥σ Cν≥0`.

The second matrix comparison also has a direct noncommuting proof. Set

`A0=MN^{-1}M+bM`, `K0=P−A0≥0`.

The last sign is exactly the position/normal Gram inequality. Then

`Umat−Rmat=M[A0^{-1}−(A0+K0)^{-1}]M≥0`.

For invertible `K0`, the inverse-difference formula writes this as

`NF^{-1}[K0^{-1}+A0^{-1}]^{-1}F^{-1}N`,

whereas

`Cν=NF^{-1}[K0^{-1}+F^{-1}NF^{-1}]^{-1}F^{-1}N`.

Their inner inverse arguments are ordered because

`A0^{-1}−F^{-1}NF^{-1}=bF^{-1}NM^{-1}NF^{-1}≥0`.

Thus `0≤Umat−Rmat≤Cν`. Approximation handles singular `K0`. Combining yields

`0≤Umat≤(1+1/σ)Rmat`.

This proves the precise whole-matrix assertion used by R193.

### Applicable odd gaps and scope

For R193, the needed `σ=16/(d+16)` is R273. Its assumptions fit k16: `d≥16`, `b≤.25342<.254`, and `d≤47≤216`. I checked the proof mechanism: choose a centered even vector field from the entire `(n+1)`-dimensional low odd spectral space, use the reciprocal-radius cutoff, retain its convex remainder to absorb the mixed gradient, and compress multiplication by `|x|²` to the same low space. No selection of a single eigenfunction satisfying all `n` constraints is made. The identities and bounds (273.2)–(273.5) have the printed signs; in particular the weighted gradient moment is

`E |x|²|∇f|²=d+bEuf²+E|x|²f(Lodd−I)f`.

All three terminal polynomial identities in R273 were independently expanded and matched coefficient-for-coefficient. Their positivity is immediate from the displayed positive coefficients, with `18908−87(d−16)>0` for `16≤d≤216`. This verifies the needed spectral argument under ordinary even stability; it does not require a spare line.

**R296 cannot reuse that pressure specialization**, since its pressure is about `.262`. Its inverse-pressure statement does not need the quantitative `2+d/16` regression factor. It only needs `Rmat≥0`. S98zzv Part 1 supplies a positive next-odd-mode gap under ordinary even stability for `b≤.38`, `16≤n≤55`. I checked its variable-radius lift and compressed-multiplication argument, and independently evaluated its exact `F(d)<8` test at the five needed tangent dimensions `d=20,…,24`. Thus the positive-defect premise is available for R296 without importing the k16 pressure interval. More generally any independently established positive next-odd-mode gap suffices for this step.

## 5. R296's normal trace and width consequences

R296 uses the corrected inverse tangent only after its first two translated-square steps provide the stated bounds `a<.240`, `T<.269`, `M≥.47bI`, `Z≤M`, `N≤F`. This audit takes those bootstrap outputs as inputs; it does not establish them from the table in §2.

With these inputs, the preceding Gram proof gives

`Λ+.930 R≤b²T/(1−b)`.

Since `Λ,R≥0`,

`Γ:=Λ+R≤b²T/[.930(1−b)] < .026903920 < .028`.

This uses the worst `b=.262,T=.269`. No k16 bound is used here.

The exact trace identity (296.3) is valid:

`Γ=b tr[(N−aF)F^{-1}(N−aF)]`.

Indeed `tr N=1`, `tr F=1/a`; expansion gives `b tr(NF^{-1}N)−ab`, which equals `Λ+R` by definition. Let `e` be a top normal eigenvector, `ξ=eᵀNe`, `f=eᵀFe`. Weighted Cauchy in the slot `e` and then its entire orthogonal complement gives

`tr[(N−aF)F^{-1}(N−aF)] ≥ (ξ−af)²/f +(ξ−af)²/(1/a−f)`

` =(ξ−af)²/[f(1−af)]`.

This does not diagonalize `F` with `N`. The complement must be included; using just the first slot loses the required strength. Also `F≤I/(2−b)` follows immediately from the **second** Gram coordinates, because `D+D^{-1}−bI≥(2−b)I`.

At `ξ≥.38`, `a≤.240`, `f≤1/(2−b)<.576`, the lower bound on Γ is greater than

`.2591(.38−.240·.576)²/[.576(1−.240·.576)] = .0305089662…`,

contradicting `Γ<.028`. The monotonic substitutions are valid: with `af<.139<ξ`, the expression decreases in `a` and `f`, and increases in `ξ` and `b`. This proves `||N||<.38` at this stage.

The R279 width reuse is legitimate with the new constants because `N≤F` gives `Eν_i²≤Ex_iν_i`. Its drift calculation then replaces `.3436` by `.2591`, and the error constant by `3(.262)²/16`. At `h=1.12`, the upper bound obtained from the positive series for `f(h²)` is **`.9673038356…<.982<1`**. Thus `u>1.12` follows. The test is a directional half-width estimate on a symmetric convex body, whose minimum equals the inradius/support minimum; it is not a statement about an arbitrary nonconvex stationary boundary.

## 6. Relation to T134 and the exterior clock

The matrix inequalities in T134 are the earlier, less refined version of the same spectral moment framework.

For `t≥0`, the Schur complement of the two random matrix fields

`A^{1/2}(A−aI)(I+tA)^{-1/2}` and `A^{1/2}(I+tA)^{1/2}`

gives

`W(t)≥tr[(Z−aM)(M+tZ)^{-1}(Z−aM)]`

` = Σ_i m_i(c_i−a)²/(1+tc_i)`.

At `t=0`, this is precisely the moment inequality `I((v−y)²)≤T` used in R193. The equality on the right is by congruence and cyclic trace; it does not assert `MZ=ZM`.

The sharper second T134 inequality is

`Λ≤b tr[(Z−aM)(M−bZ)^{-1}(Z−aM)]=b²Φ`.

This follows directly from the exact identity in §3 and `K(Z)≥N`. R193 improves it by retaining the positive remainder `(1−ab)²tr(K(Z)−N)` and lower-bounding that remainder with the normal defect. T134's originally printed extra factor `1/(1−a²b²)` is a harmless weakening, as its closing correction states.

The exterior displacement comparison is a distinct ingredient. Its exact algebraic loss

`(1−ab)/(1+at)−E Σκ_i²/(1+tκ_i)=[Λ+tW(t)]/(1+at)²`

is valid by expansion and `EH=1/a−b`. Jensen and the concave model-tail comparison then give the defect budget against `x−a`. The clock bounds `.586<ω` and `E_{μ1}t<1.2` have consistent signs: conditional monotonicity gives `z/2≤E[t|z]≤3z/4`, and simultaneous scaling gives

`E z^j[zΨ_z+2p(t)]=(4+j)E z^j` for `j=0,2`.

The weighted Jensen/Cauchy steps yield `E z²≤4/[2−(5/6)p(sqrt6)]`; since `p(sqrt6)<1/2`, `(3/4)sqrt(Ez²)<1.2`. The lower-clock comparison was independently recalculated: the two Gaussian moment enclosures in T134 follow from direct Taylor bounds, and directed substitution gives `ω>.58694311…>.586`.

R296's tighter clock and damping `.972` are an additional scalar refinement of this same argument, not consequences of the universal T134 constants alone. Its four antiderivative polynomials replay successfully with exact rational Bernstein arithmetic; their minima are `.0002472249661`, `.0003773765710`, `.0001783134911`, `.0007614885487`. The full translated-square table that consumes them remains outside this report's verdict.

## 7. Deliverables and remaining boundaries

Replays are in `replays/cap/inverse/`:

- `independent-inverse.py`: independently reconstructed R245/R300 quartics, band apertures, inverse coefficients, normal trace, width estimate, spectral polynomial identities, chord identity and T134 clocks.
- `independent-inverse.log` and `.json`: exact decisions and printed outcomes.
- `R296.py` and `R296.log`: unchanged archived four-clock replay; it does not verify the matrix identities or the whole R296 bootstrap.

All signs were tested with exact rationals; SymPy was used for symbolic expansions and rational polynomial identities, with package code isolated in `the Python environment`. The analytic comparisons above, not sampled matrices, justify the noncommuting extensions.

The corrected inverse/Gram foundation is usable in the high-band proofs **with the precise premises above**. Remaining checks include the source of each band's moment floors and upper caps, the full translated-square bootstrap supplying the R296 aperture, the R193 final selector and its other angular/derivative inputs, and the other teams' global contact construction and cap-48 theorem. This report establishes no new profile exclusion or equality classification on its own.

# Common long-pole prerequisites — independent audit, 17 December 2026

**Verdict.** R075, R077 and R079 are valid under their stated compact, smooth, centrally symmetric, convex, Gaussian-stationary, ordinary even-volume-stable hypotheses. I independently derived their shared covariance, normal-floor, rolling-support, variance and coordinate-barrier mechanism and reconstructed every numerical row in exact rational arithmetic. R090's signed coupled long-pole implication and its five numerical parameter rows also pass. No spare Gaussian line or fixed-dimensional-to-dimension-free inference is involved in these support estimates.

Coordinated scope with `outer34`: that auditor owns the 44 subsequent R080–R088 support rows, R092/R093/R094/S095 and their final outer-contact assemblies. This report supplies their shared general method and checks the earlier R075/77/79 inputs, plus R090. It does not assert those later row-specific numerical conclusions merely because the method is valid.

## 1. Sources and reproducibility

Pinned originals are from commit `base-edition`. R075, R077, R079 and R072 were fetched at their full filenames and saved under `replays/spectral/longpole/`. The other sources read were `RANK-R047-POLAR-CIRCUMRADIUS.md`, `RANK-R053-RANK-FOUR-PRESSURE-0884.md`, `RANK-R056-RANK-FOUR-POLES-0870.md`, G029, G079, R090, and S063/S064. Beware the original internal R-number aliases: the `R047-DILATED-INWARD-FRONTS` and `R070-DUAL-BODY` files are different arguments.

Independent executables and complete outputs:

- `check.py`, `check.out`, `checks.json`: 11 full support rows, including all four polar tests at both pressure endpoints; all quartics, variance bounds, covariance/radius apertures and rolling conditions; two rank-seven trace cutoffs; R090's normal floor; both R075 short-support discriminants.
- `coupled.py`, `coupled.out`: all five R090/R91a rows, 40 polar polynomial signs and exact AM–GM budget tests.
- `short.py`, `short.out`: exact exponential-series enclosures for the mass/pressure ratio, the convex pressure chord, and the positive short-support multipliers.

These were newly implemented from the mathematical formulas with exact `Rational` arithmetic, not copied success flags. Every sign comparison uses exact rational coefficients. Decimals in the logs are displays only; the principal support row output also records the exact fractions in JSON. Runs completed successfully. The scope excludes a search over possible bodies.

## 2. Normalize the pressure and the dimensions correctly

Write n for the essential ambient dimension and d=n−1 for the actual tangent dimension. Let A=dν≥0, q=tr A² pointwise, H=tr A=u−μ, u=x·ν, U=Eu, X=x^top. E is Gaussian boundary probability expectation. **μ is pressure; β=3−Eq is the scalar denoted b in R075/R077/R079.** They must not be interchanged.

Set

    M=Eνν^T, T=Exν^T=EA+μM, Σ=Exx^T=I−M+μT.

M and T are positive definite for a full-dimensional compact convex body and μ>0. The identities follow directly from tangential Gaussian integration by parts. In particular

    E|x|²=d+μU,   U(U−μ)≤d,
    U≤R_n(μ)=(μ+sqrt(μ²+4d))/2.

The second inequality follows from u²≤|x|² and Jensen; it needs no pressure-contact or mass hypothesis.

### Full-direction covariance, without commuting M and T

For each constant v use the even vector test `(x·v)ν−Tv`. Product differentiation and summing ordinary scalar stability give

    β T²−μ[T+TM+MT]≥0.

Taking an eigenvector of positive T shows β>0. Congruence by T^−1 gives

    T^−1+M T^−1+T^−1M≤(β/μ)I.

The inverse of `Y↦JY+YJ`, J=I/2+M, is the positive map

    Z↦∫_0^∞ exp(−tJ) Z exp(−tJ) dt.

Applying it and inverting positive matrices proves

    T≥(μ/β)(I+2M).

This holds along **every** axis, including the actual longest pole; restricting the original test only to a T-eigenbasis would not by itself justify that use. No joint diagonalization is needed. Its trace gives `(n+2)μ≤βU`.

A second even centered vector test makes the normal-floor inequality transparent. For a constant v put `w=T^−1Mv`, f=ν·v−x·w. Then E(fν)=0, and

    Q(fν)=E|∇f|²−Ef²
         =v^T[EA²−M+μM T^−1M]v≥0.

Taking its trace and using the inverse covariance bound yields

    Eq≥1−μ tr(M T^−1M)
       ≥1−β Σ_i m_i²/(1+2m_i),
    2/β≥1−Σ_i f(m_i),  f(t)=t²/(1+2t).

This is the common lower bound on 2/β used in the quartics.

### Pressure cap and the crude long-radius cutoff

Convexity gives Eq≥(U−μ)²/d, while the centered coordinate inequality gives

    (n+2)μ≤βU≤[3−(U−μ)²/d]U≤2R_n(μ)+μ.

The last cubic is increasing on [μ,R_n(μ)]: its derivative decreases to μ/R_n(μ)>0 at the upper endpoint. Thus `(n+1)μ≤2R_n(μ)`, or `μ²≤4/(n+1)`. Consequently `μU≤2` and `E|x|²≤n+1`.

If Le is a farthest pole, convexity and symmetry give u≥L|ν·e|. Hence

    L² E(ν·e)²≤Eu²≤n+1.

This proves the simple rank-seven cutoffs and the upper normal-moment endpoints in R090.

## 3. The normal-floor quartic is sufficient, not a sample test

Let y=λ_min(M), so 0<y≤1/n. Convexity of f implies that, with all m_i≥y and Σm_i=1,

    Σ f(m_i)≤d f(y)+f(1−dy).

Coordinate Cauchy on an M-eigenvector of eigenvalue y, together with Σ=I−M+μT and the full-direction lower bound, gives

    1−d f(y)−f(1−dy)≤2/β
      ≤[y+sqrt(y²+4y(1−y)/μ²)]/(1+2y).

Replacing μ by a lower pressure endpoint weakens the upper bound. Clearing positive factors and then squaring gives precisely

    (2+y−nd y²)²−(3−2dy)²[y²+4y(1−y)/μ_min²]≤0.

Both sides before squaring have the required positive sign on 0≤y≤1/n. If its polynomial at y=y0−z has all positive ascending coefficients, then y≤y0 is impossible. Since `1−d f(y)−f(1−dy)` increases up to y=1/n, this yields the displayed β<β0 and `(n+2)μ/β0<U`. Every such coefficient and scalar aperture check in the 11 original rows passed independently.

## 4. Rolling support and its uniform hinge

The curvature bound A≤H I≤(L−μ)I gives a rolling radius η_L=1/(L−μ). The strict-curvature prerequisite can be obtained here rather than silently assumed: the least principal curvature is a nonnegative viscosity supersolution of

    D κ_min≤(1−q)κ_min−μ κ_min².

It is strictly positive at a farthest point, since the body lies inside its tangent sphere of radius L. The strong minimum principle on the connected compact boundary gives positivity everywhere. The Gauss parametrization is therefore legitimate. Its support along a great circle of normals satisfies h″+h≥η_L with h(0)=L, h′(0)=0. Integration with the positive sine kernel and central symmetry gives

    u≥Lz+(1−z)/(L−μ),  z=|ν·e|.

If L≥L0 and μ≥μ_min, the lower expression is increasing in L whenever

    z≥1/[1+(L0−μ_min)²].

For fixed η<1/(L0−μ_min), let l=L0−η and k=c−η. The verified condition `k/l>1/[1+(L0−μ_min)²]` therefore proves

    (u−c)²≥(lz−k)_+²,
    (u−c)_+²≥(lz−k)_+².

The second form is the one needed by coupled R090. This step is uniform for all L≥L0; simply replacing the rolling radius by its value at L0 without the monotonicity check would be invalid.

## 5. Variance budgets and the exceptional R079 row

Let V=Var(u). Ordinary centered dilation stability and the trace-square estimate give

    2V≤(1−Eq)U²−μU,
    Eq≥[V+(U−μ)²]/d.

Eliminating Eq yields

    (2d+U²)V≤dU²−dμU−U²(U−μ)².

Thus the polynomial printed in R077 proves `E(u−c)²<v` if it is positive on the verified whole U interval. Its numerator is increasing in μ when `2U(U−μ_max)≥d`, which holds in every original row except R079 row5.

For that exception the exact possible error on replacing μ by μ_max is at most

    [d/2−U(U−μ_max)]_+².

It is largest at the lower U endpoint and equals `.024764²=.000613255696`. The independent variance Bernstein minimum is `.072669375163`, so the corrected margin remains positive. The original correction is sufficient and must be retained in later reuse. The later R081/R087 low-U variants need their own analogous piecewise handling; outer34 owns those rows.

## 6. The four polar tests imply the signed contradiction

For the farthest axis set X_e=x·e, N_e=ν·e. The odd scalar function φ(X_e)=−X_e Q(X_e²) is used in an **integration identity**, not as an inadmissible odd stability speed:

    E[(1−N_e²)φ′−(X_e−μN_e)φ]=0.

The mean-zero even vector stability has already supplied

    E[(μ/β0)(1+2N_e²)−X_eN_e]≤0.

Add the identity and λ times the hinge-minus-variance-budget. If Q>0, the adverse sign is X_eN_e≥0. With s=|X_e|, z=|N_e| and R=1+a3s², multiplication by positive R² gives

    A z²−Bz+C+λR²(lz−k)_+²,
    A=R²(2μ/β0+Q1), B=R²s(1+μQ),
    C=R²(μ/β0−λv−Q1+s²Q), Q1=Q+2s²Q′.

For `Q=a1+a2/(1+a3s²)`, one has Q1≥a1−a2/8>0, so A>0. The four polynomial conditions have exactly these roles:

1. `4AC−B²>0` on [0,cut] proves positivity without the hinge.
2. `lB−2kA>0` for s≥cut places the unhinged quadratic's minimum beyond z=k/l; its minimum before the hinge is then at that endpoint.
3. The combined discriminant is positive on [cut,1.6].
4. Its expansion in s−1.6 has positive coefficients, proving positivity on the entire unbounded tail.

The combined discriminant is

    4(A+λl²R²)(C+λk²R²)−(B+2λlkR²)².

It proves positivity of the hinged quadratic beyond the seam, and at the seam needed in item2. All boundaries are included. The full integrand is affine in μ, so checking both pressure endpoints suffices. **The discriminant itself need not be affine in μ**; affinity is applied only after each endpoint integrand has been proved positive. Dividing by R² and averaging gives a strict positive number, contradicting the nonpositive expectation. This establishes L<L0.

## 7. Exact verified support scope

These are essential ambient dimensions n, not tangent dimensions.

| Original | n | Pressure interval | Proved L bound |
|---|---:|---|---:|
| R075 I | 4 | [.75,.80] | <5.4 |
| R075 II | 4 | [.80,.848] | <5 |
| R077 I | 5 | [.73,.77] | <6 |
| R077 II | 5 | [.77,.817] | <5.1 |
| R077 III | 6 | [.707,.756] | <6.5 |
| R079 1 | 5 | [.702,.73] | <6.5 |
| R079 2 | 5 | [.75,.77] | <5.4 |
| R079 3 | 6 | [.687,.707] | <7 |
| R079 4 | 6 | [.73,.756] | <5.6 |
| R079 5 | 4 | [.72,.759] | <6.2 |
| R079 6 | 4 | [.78,.80] | <5.2 |
| R077 rank7 | 7 | [.704,2/sqrt8] | <7.7 |
| R079 rank7 | 7 | [.676,2/sqrt8] | <8.14 |

There is no mass restriction in these long-radius bounds. The rank-seven rows use y>.135 and y>.121, respectively, followed by `L²y≤8`; their quartic constant terms reproduce .04613198473657 and .00227302180380. The smallest normal-floor control among the 11 full rows is >.00045107, the smallest variance control before its exceptional correction is >.01132837, and the smallest polar control is >.00277676. Complete values and exact fractions are retained, not only these summary minima.

### R075's short pole requires its extra mass/contact assumptions

This separate conclusion is `r_in>1.38`, valid in arbitrary ambient rank once the stated contact assumptions hold: interior m≥.67438, P=j2(m), and μ≤r2(m)−1/r2(m). It is not a consequence of the pressure-only long-radius theorem.

The ratio p=P/m decreases with m, and exact exponential lower sums give p(.67438)<.724. For μ∈[.83,.848], the contact inequality also gives

    p≤p0(μ)=R/(exp(R²/2)−1),  R−1/R=μ.

This function is convex there. Its exact derivative formula in S063, together with p0>.70, R>1.49 and d′>−.46, gives a positive second derivative. The endpoint enclosures are p0(.83)<.723668048839 and p0(.848)<.709751766932. Thus the chord through (.83,.724),(.848,.710) dominates it.

The S063 coordinate identity with S064's P0,Q0,F0 has discriminant

    4Q0F0−[μP0+pM0]².

P0,Q0,F0 are positive through Y=1.905, and M0 dominates the full Gaussian positive series; its tail denominator check is `10395(1−1.905/13)>8600`. The independently verified degree10 Bernstein minima on [0,1.905] are .01293673006999 and .03414927642519 at the two endpoint pairs. Below .83 use monotonicity in both positive coefficients; above it use concavity along the chord. Since 1.38²<1.905, the coordinate identity contradicts support≤1.38. Full dimensionality ensures the strict integrand is positive on a boundary set of positive measure.

## 8. R090's coupled long-pole implication

Here n=5, β=3−Eq, m_e=Eν_e². The normal-floor quartic at μ_min=.5567,y0=.047 has strictly positive coefficients (constant .01559336738236), so m_e>.047 throughout all five rows. If L≥L0 then `m_e≤6/L0²` by §2. The directional covariance gives `Ex_eν_e≥h/β`, h=μ(1+2m_e).

For β0=2.5 and γ>0, AM–GM gives the exact useful inequality

    h/β≥h/β0+γ(Eq−.5)−loss(h),
    loss(h)=(sqrt(γβ0)−sqrt(h/β0))².

Indeed the right side simplifies to `2sqrt(γh)−γβ`, and `h/β+γβ≥2sqrt(γh)`. The loss is convex in h, so its maximum on the genuine interval lies at an endpoint. The script proves the endpoint comparisons with rational squaring, not floating square roots.

The polar test at r0=μ/2.5 and the positive-part hinge gives

    0<h/2.5−Ex_eν_e+λ[E(u−c)_+²−v].

Combining with the preceding lower bound on the signed covariance and `loss<λ(v−Vtarget)` yields

    E[γ(q−.5)+λ(Vtarget−(u−c)_+²)]<0.

The ordinary-square version follows by increasing the subtracted square. This is a **conditional coupled moment restriction when L≥L0**, not an unconditional radius bound or a contact exclusion.

| R090 row | Pressure interval | L0 | Target V | Largest AM–GM loss | Available budget |
|---|---|---:|---:|---:|---:|
| R91 1 | [.5567,.605] | 7.8 | .08 | .000502817991 | .00075 |
| R91 2 | [.605,.620] | 7.6 | .08 | .000328957342 | .00075 |
| R91a 1 | [.5567,.580] | 8.3 | .157 | .000352574066 | .00045 |
| R91a 2 | [.580,.605] | 7.9 | .157 | .000332030968 | .00045 |
| R91a 3 | [.605,.620] | 7.6 | .157 | .000288001463 | .00045 |

All rolling conditions and every one of the 40 polar endpoint signs passed. This also justifies the analytic R090 method reused by the higher-rank/coupled rows in the outer34 work; their changed row-specific constants still need their own checks.

## 9. What remains outside this report

These estimates require the stated smooth compact convex stationary ordinarily even-stable core. They do not establish existence or essential-factor reduction, make a product-stability claim, or exclude a mass interval without a separate cost comparison. No pressure window may be widened, no lower endpoint moved, and no short-support mass hypothesis discarded by citing this report.

The common barriers needed by outer34 are verified. The only correction required in the original tables is the already documented R079 row5 variance correction, which is quantitatively sufficient. Recommended presentation changes are to distinguish μ from β, include the full-direction Lyapunov argument, state the rolling monotonicity condition, and apply pressure affinity to the integrand rather than its discriminant.

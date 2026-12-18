# Angular and regression inputs to the cap 48 — independent audit

**Transport follow-up completed:** `cap-transfer.md` now closes the previously outstanding S98zy/S98zza/S98zzb, S98zzs, R187 and R270 pricing interfaces for R186–189. Consult it for the current conditional cap-48 synthesis.

**Follow-up completed:** `angular-foundations.md` closes the local foundation/roof interfaces listed as open here, adds an all-rank `.62` Gauss certificate and supplies the missing S98zzq rank-envelope test. This report preserves the first-pass boundary; use the follow-up for current verification status.

2026-12-17. Inputs are the immutable DOT source at `base-edition`, copied under `../replays/angular/original/` or in the shared `../src/`. **Effective core dimension is n, tangent dimension is d=n−1.**

## Verdict and remaining boundary

**The angular part G170/G173/R269 is independently proved, including its weighted Gauss identity, endpoint transport, matrix inequalities and exact polynomial signs.** The R269 pairs `(3.2,2.079)` and `(9,5.562)` are valid for tangent `d≤50`, i.e. effective `n≤51`. In the cap chain their required application is `n=49`, hence `d=48`; there is no dimension mismatch. They do not apply to arbitrary larger core dimensions merely because a witness can be padded or reduced to another ambient dimension. The unrestricted pairs in G173 remain available there.

**The new noncommuting covariance arguments in S98zzr §3, S98zzt §1, and R266 §§1–2 are sound under their explicit moment/stability inputs.** I reconstructed these arguments. I also reconstructed the gamma-tail mechanism, the R265 isotropic projection and all R265/R266 terminal scalar tests. Their independent exact checks pass. R265's apparent circular use of `L≤.97T` is resolved by Rank R184 §1, which proves that estimate before invoking R265.

**This is not an end-to-end proof of the rank cap 48.** The narrowed remaining interfaces are the actual-contact reductions, the V117 positive Jacobi/odd regression forms and moment identities, the exterior comparison and compression used to enter S98zzo–p, and the R161/R164/R165 angular variance/absolute-operator formulas used by that entry. Their range-independent versions must be checked and supplied by the foundational audit. R180/R184's weak-axis mechanism is algebraically consistent; its replay verifies the displayed reduced signs, not those preceding global inputs. No counterexample to a displayed angular or regression inequality was found.

In particular the R186/R188/R189 final contradictions in `cap.md` may now use the angular inputs below and the **conditional** regression verifications here. The cap cannot be promoted solely from these calculations.

## 1. Direct weighted Gauss derivation

Let the core be smooth, compact, convex and Gaussian stationary, with outward `A=dν`, `H=u−b`, intrinsic covariant derivative and Gaussian surface probability `E`. Write `s=|A|`, `α=A/s`, `a_i=κ_i/s`, `C_ijk=∇_i A_jk`, `g_i=∂_i s=Σ_j a_j C_ijj`, and `χ=tr α³`. At positive s the Codazzi tensor C is fully symmetric and

`div_γ A = ∇H−A xᵀ = 0`.

Set `D=α²` and the tensor

`B_ijkl=A_ik D_jl−A_jk D_il`.

The antisymmetry in i,j and the Gauss commutator give, in a principal frame,

`B_ijkl ∇_i∇_j A_kl = Σ_ij κ_i² κ_j a_j²(κ_j−κ_i)`

`= tr A⁴−(tr A³)²/q =: G`, where `q=s²`.

This is the `φ(t)=t, D(t)=t²` specialization of the general tensor construction in S98w, but the contraction has been expanded here rather than accepted by reference. Weighted integration by parts gives `EG=−EP`, where

`P=(div_γ B)_jkl C_jkl`.

For explicit verification, differentiating a spectral function gives

`s(div_γ D)_l = g_l−2a_l² g_l`.

Indeed `D[i,l]=a_i+a_l` and `div_γ A=0`; the terms involving `Σ_i C_lii` cancel the Gaussian drift. On expanding `div_γ B` the result is exactly

`P=Σ_ijl [a_j(a_i+a_l)−a_l²] C_ijl² −Σ_i g_i²`

`  −2Σ_i g_i[a_i Σ_j a_j² C_ijj−a_i²g_i]`.

These are the coefficients printed in G170. No stability, pressure aperture or rank bound entered. The stated `s>0` hypotheses suffice. If zeros of A are allowed, the tensor `A⊗(A²/|A|²)` extended by zero is homogeneous of degree one and locally Lipschitz; at a zero of a smooth positive-semidefinite A its first derivative vanishes. Thus the same weak integration by parts follows by the chain rule, with zero contributions at such points. This addresses the apparent normalization singularity without introducing a lower curvature bound.

## 2. Singleton reduction and complete angular certificate

To prove `E(q|∇χ|²+ωG)≤c EK`, it suffices pointwise that

`cK+ωP−q|∇χ|²≥0`, where `K=|∇A|²−|∇s|²`.

For three distinct indices the angular-gradient term vanishes. The average P coefficient is `[2(a_i a_j+a_i a_l+a_j a_l)−a_i²−a_j²−a_l²]/3≥−1/3`; hence `c>ω/3` suffices.

For a singleton i put `t=a_i`, `h²=p=1−t²`, `v=C_iii`, `r_j=a_j`, `v_j=C_ijj` for j≠i, `R=Σr_jv_j`, `Z=Σr_j²v_j`. The independent expansion is

`P_i=t²v²+Σ(4tr_j−t²)v_j²+(2t²−1)(tv+R)²−2t(tv+R)(t²v+Z)`.

Subtracting the angular square `9[t(t−χ)v+Z−χR]²` and adding `c[v²+3Σv_j²−(tv+R)²]` gives the G173 block exactly, with `D=3c−ωt²`, `L=c+ω−2ωt²`, `N=t(L+ωt²)`. In particular the multiplicity three of `C_ijj` is essential and is correctly retained.

For p>0 transport the probability weights `r_j²/p` at the points `(r_j,v_j/r_j)` to first-coordinate endpoints 0,h, preserving each second coordinate, then take its conditional means U,V at the endpoints. This preserves R,Z and χ and decreases the positive diagonal cost because its first-coordinate weight `D+4ωtr_j` is affine and nonnegative. Zero curvature slots have a nonnegative independent cost and may be dropped. The transported h mass is

`w=Σ_{j≠i}(r_j/h)³`.

It is genuinely a probability mass. If `d≤50`, Hölder gives `w≥1/√(d−1)≥1/7`. It is **not** a bound on each principal fraction. For d=1 or h=0 the block is treated directly; it is nonnegative. The argument also covers w=1 and absent conditional means.

The resulting matrix in `(v,√(1−w)U,√w V)` has precisely the entries displayed in G170/G173. I rebuilt its three leading minors from those entries, substituted `t=2u/(1+u²)`, `h=(1−u²)/(1+u²)`, and cleared powers 6,8,10. Their bidegrees are exactly `(12,2),(16,3),(20,3)`.

`../replays/angular/independent-angular.py` uses exact rational functions for the matrix and a separate rational power-to-Bernstein transform. It does **not** import any archived replay. Both closed u intervals and the full w interval are checked. Positivity of every coefficient proves positivity throughout each rectangle; this is not a sampled test. The original `G170-replay.py`, `G173-replay.py`, `R269.py` also ran unchanged successfully. All 13 pairs (one G170, four G173, eight R269) are checked; exact fractions are in `independent-angular.json`.

For the cap's two new pairs, the smallest coefficient over all three minors and both rectangles is respectively `0.659097847…` for `(3.2,2.079)` and `0.848884474…` for `(9,5.562)`. The full exact minima, not rounded table values, decide the signs.

## 3. G173's directional improvement

For `W=α+χννᵀ`, each symmetric ambient derivative `B=s∇_iW` satisfies `B:α=0` and `B:(ννᵀ−3γ)=0`, where `γ=α²−χα`, `V=|γ|²`. In the norm `|B|²−3(B:ννᵀ)²/8`, the squared dual distance of `vvᵀ` to the annihilator span is

`1+3h²/5−y²−(8h/5−z)²/(8/5+9V)`.

Here h≥0, y≥0, `z≤√(4/3)y`, `9V≤4/3`. These last estimates follow from `λmax(α)≤χ^(1/3)` and the maxima of `3(χ^(1/3)−χ)` and `9(χ^(4/3)−χ²)` on [0,1]. Minimizing over `z≤√(4/3)y`, y≥0, or applying the two-variable Cauchy inequality when z≥0 and treating z<0 directly, gives a subtraction of at least `3h²/5`. Thus the dual norm is at most one. This proves the stated operator estimate without a hidden lower bound on z.

Consequently `q|∇(We)|²≤K+2G+(5/8)q|∇χ|²` for every fixed ambient unit e. Combining with the `(3.2,2.198)` pair gives `Eq|∇(We)|²≤2.37375 EK<2.374 EK`. The Frobenius estimate retains its larger coefficient. No directional/Frobenius substitution is justified outside this step.

## 4. Analytic regression steps reconstructed

### Complementary spectral mass — S98zzr (R.2)

The measure in the eigenbasis of `M^(−1/2) Z M^(−1/2)` has mass `f_iᵀMf_i`. A generalized eigenvector `Ze=c_*Me` therefore contributes exactly `m_*=c_*|Me|²/(eᵀZe)`. The total mass is `m0=(1−B)/a`, centered first moment `−Λ`, centered second moment at most bT. Applying Cauchy to **the complementary mass**, then clearing `m0−m_*`, gives

`bT ≥ m_*[(c_*−a)²+bT/m0+2Λ(c_*−a)/m0]+Λ²/m0`.

Using `1/m0≥a`, c_*≥c>a and dropping the nonnegative last term proves (R.2). This proof uses no commutation of M and Z and does not allocate the same variance twice.

### Joint radial covariance — S98zzt (T.1)

The centered even scalar `ψ=s−Es` and vector `Φ=x_eν−Fe` may be paired in the ordinary nonnegative stability form. Its exact mixed value is

`Q(Φ,ψ)=−2EψAe−bEψννᵀe+(Fe)Eψq`.

The support identities give `|Eψq|≤b²(L+x√L)` and `Q(ψ,ψ)≤b²[(x+m√L)²−2v]`, with m≤1. Cauchy in the **same** form, followed by ordinary Cauchy on the normal term, proves (T.1). Hence the radial variance spent in the ordinary covariance cannot also be retained at full size in the Jacobi term. The square-root radicand is nonnegative because it bounds `Q(ψ,ψ)≥0`.

The shared two-field estimate (K.1) in S98zzk §1 also follows directly by testing `φ+λΦ`, completing the normal square and minimizing the tangent quadratic with matrix `QI−Z`. Its use requires that matrix to be positive, supplied here by the independently stated Q and operator apertures. The subsequent directional numerical tests do not establish those apertures themselves.

### R266: nonsymmetric affine drift and reflection bound

For a constant, possibly nonsymmetric C0, put `h=xᵀC0ν`, `g0=νᵀC0ν`. Direct ambient differentiation gives

`(D+1+q)h=2A:C0+b g0`,

`div_γ(ΠC0ν)=A:C0+b g0−h`.

Thus for centered ψ, `J(ψ,h)=2E∇ψ·ΠC0ν+bEψg`, exactly (266.2). The transpose in `∇h=ΠC0ν+A C0ᵀx` is essential and is correctly retained in the argument. A symmetrization in only one slot would not be justified.

For centered fields `J=Q+2E` is positive and `Jtilde=2E−Q` has bilinear absolute value bounded by the J Cauchy product: apply Cauchy separately to the nonnegative forms Q and 2E. Pairing `J+Jtilde=4E` with `T0,μW+mT0` yields (266.1), including its factor 1/2. The displayed two radicals in QW combine by Cauchy into (266.3), because their second squared factors add to `2.5Y+b²X/4`; the Z0 terms cancel exactly. No commutation or independent covariance budget is used.

The moment sandwich formulas in R245 follow from the same position-normal Gram matrix and square completion. S98zzq's extension to b≥.25 is legitimate: in the two normalized coordinates its spectral variable is respectively below 11 and 9, and the stated large-z bound covers [9,11]. The old cap `Sym C≤1.067I` improves when b and the M floor increase. R247's `.86I` cap is used only after the `.80` operator aperture is available.

## 5. Relative tails and exact scalar closure

The R242 tail comparison is a valid relative estimate. With `Dt/2≤−.975(t−c)` and `|∇t|²=4εℓ`, define the stated gamma-resolvent g above A0. The identity `.975(t−c)g−2ε0 t g'=h` holds by differentiation. For j≥1, `h(t)/(t−c)` is nondecreasing, so g'≥0 by the weighted upper-tail-average formula. Extend linearly from c to A0 and by zero below c. Testing the drift and using the actual gradient below A0 proves `Eh≤2g(A0)εEℓ/(A0−c)`. Continuity of g makes the weak integration by parts legitimate; no missing boundary delta is introduced.

I independently checked all five S98zzq and nine R265 tail rows, including `ε0≥(P y_+)²`, `J>A0>c`, and the exponential upper bound from the reciprocal of the first 51 positive Taylor terms. Every printed uniform tail bound holds, including the tight `.000715` second moment in S98zzq. The limit L=0 is never obtained by dividing by L; the conclusions then follow from positivity. The baseline inverse bound forces L=0 if T=0.

R265's subtraction `A−θΠ`, `θ=a(1−B)/δ`, is the orthogonal projection onto the isotropic tangent direction. It saves both the same mixed coefficient and the corresponding variance, with no double counting. The independent degree-four Bernstein minima for its `.112` coefficient on the six rank tiers are

`0.0014084391, 0.00078526788, 0.000059016873, 0.00011699277, 0.00033947175, 0.00110218137`.

`independent-regression.py` reconstructs R265's two tilt closures without importing their rounded conclusion. The final contradiction gaps are `0.000472344814…` and `0.000345936743…`; the inverse ratios are `0.9465858003…` and `0.9221044556…`.

For R266 I evaluated the affine Young majorant at the three vertices `(Γ,X)=(0,0),(τD,0),(τD,τD)`. I checked the last square root by a rational squared inequality with a strictly positive comparison side, not floating evaluation. The four final inverse upper bounds are

| y strip | L/T upper bound | contradiction gap using printed caps |
|---|---:|---:|
| [.50,.78] | .894874723234… | .00055 |
| [.78,.90] | .898806232475… | .00032 |
| [.90,.932] | .899855030700… | .00067 |
| [.932,.98614] | .897999855544… | .00049 |

The c=.717 improvement is confined to the final strip, exactly as stated. All joins are checked both ways. These are necessary contact inequalities for `T>0`; they do not by themselves exclude a contact. This chain concerns the 16/17 tie, effective `n≥17`, on `.25≤b≤.25342`, with earlier S98zzp–t using the harmless wider enclosure b≤.254.

## 6. Weak-axis rank compression and version correction

In R180 §2, the Sylvester equation `PR+RP=2M` gives diagonal equations in the eigenbasis of R, sufficient for the Vi identities even though M and P need not commute. Expanding `Q(UK,G)` gives the printed mixed formula: the term `PC−M` has diagonal `PH`, and `Z−MC` has diagonal `Vi−MH`. Since the remaining Jacobi tensor is symmetric, replacing C+FK by its symmetric part **in that whole pairing** is valid.

The bound for the cross block of S follows from positive semidefiniteness: `||S_low,high||_F²≤tr(S²)/4`; with `trS=1` and `S≤σI` this is at most σ/4. The low-block terms have a negative diagonal coefficient that absorbs their positive S² cost. The convex decreasing function G(t) is correctly controlled by its endpoint chord on `[g,t0]` and by monotonicity above t0. Retaining the signed per-axis Hermite remainder is legitimate. These observations reconstruct the mechanism of R180/R184; they do not establish R179/R161's prior angular variance estimate.

**Actual source mismatch found and resolved:** `S98zzp-replay.js` still contains the superseded `2.401` displacement coefficient, `.747` split and old low-y trace. It runs successfully but cannot certify corrected S98zzp. `R184a-replay.js` is the applicable companion: it uses `2.213`, `.720`, and `da²≤2y−B(2y−L)`. Keep the old output as historical only. R184a's correction is mathematically consistent with the basic S80 trace reproduced in `cap.md`; no stronger trace is assumed here.

## 7. Precisely what is not independently closed here

The following are interfaces still owed by the other audit modules or a further reading; this is a **verification boundary**, not an assertion that the cited results are false.

1. A genuine T133 maximizing dimension-free contact has a compact convex smooth core, the correct orientation and b>0, ordinary even stability, and permission for the free-line odd tests. In particular padding an arbitrary fixed-dimensional stable set does not supply the latter.
2. V117's full positive Jacobi splitting, moment identities and normal regression Schur form; T134's directional matrix compression and B147's damped exterior comparison. The direct G170 proof above does not require any of these, but S98zzo onward does.
3. B119/S98zzn's exterior hazard bounds and R240/B158's exact 16/17 reference-radius aperture. They are used to enter `y<.987` and later `.98614`; scalar checks made inside that aperture cannot validate it.
4. The range-independent R161 centered matrix variance formula, R164 moment floor, and R165 absolute directional operator projection and centered-ground estimates. Their numerical conclusions from another pressure band are **not** imported. The new K.1 and T.1 algebra is verified above, but depends on valid bounds for N, Q, and Z to be inserted.
5. S98zzo's three preliminary operator bootstrap rows and the full S98zzq angular normal-tilt assembly rely on those interfaces. The S98zzo preliminary and iterative scalar tests, relative-tail and terminal scalar portions are checked here. A replay of S98zzp–t alone is not a proof of these entries.
6. The transport/pricing lemmas S98zza/zzb/zy, R187/R270 and the final terminal inequalities are outside my assigned ownership; see the corresponding auditors and `cap.md`.

No source needs to be fetched merely to complete the angular theorem. The remaining items need analytic validation, not more grid sampling. The appropriate publication statement is that the angular/rank-corrected finite certificates and the new regression algebra have been independently checked, while the full rank-cap theorem remains conditional until the listed contact and ground-form interfaces are closed.


## 8. Completed replay ledger

All runs finished locally. `R184a-replay.js` (corrected S98zzp), `S98zzr-replay.js`, `S98zzt-replay.js`, `R184.py` and `R180.py` pass their stated finite tests after script inspection. The archived R184/R180 programs use exact rational Bernstein coefficients and outward rational square roots (`isqrt` at denominator 10^8); their final sign decisions use exact rationals. R184's smallest final gap is `.000302971748836…` and its smallest r0-check coefficient is `.000019252253477…`. Both eight-row partitions and their endpoints are covered. These are proofs of the reduced polynomial implications, not independent surface optimizations.

The corrected R184a low-y minima reproduce `.01735314392608, .007097396590432, .028213412215432, .04452318869590`. Its six high-y minima reproduce `1.33647700902912, .935402961865936, .008326707278718, .004823572937274, .011656802142139, .027096610322514`. The two extra rank checks also pass. Three trailing `99999` values in that replay's output are **unused array sentinels**, not verified signs; no argument here uses them. The same caveat applies to the historical S98zzp output. The JavaScript programs return printed minima, not an assertion that the geometry has been checked.

`independent-start.py` separately reconstructs S98zzo's two initial broad starts and three successive bootstrap rows with exact fractions and rational outward square roots. The broad squared gaps are `.0016747796` and `.0029046944`; the three bootstrap contradiction gaps are `.00603108227…`, `.00273185158…`, `.00087952313…`. Its c and μ updates satisfy the printed ceilings; in particular the first c update is `1.5049785639…<1.505`. These checks validate the constants conditional on the analytic inequalities entering S98zzo; they do not remove interfaces 1–4 above.

Originals and SHA-256 provenance: `../replays/angular/provenance.json`. Independently authored complete certificate runs: `independent-angular.py/.json/.log`, `independent-regression.py/.json/.log`, `independent-start.py/.json/.log`. Original replay logs use `<source-file>.log`. The unused `independent-angular-symbolic.py` is an earlier slow implementation, retained as intermediate work; use `independent-angular.py` for the completed certificate. No original source file was altered.

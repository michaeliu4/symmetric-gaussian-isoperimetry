# Cap 48: closure of the angular, regression and exterior foundations

**Transport follow-up completed:** `cap-transfer.md` now closes the previously outstanding S98zy/S98zza/S98zzb, S98zzs, R187 and R270 pricing interfaces for R186–189. Consult it for the current conditional cap-48 synthesis.

2026-12-17. This continues `angular.md` and supersedes its open interfaces 2–5. Read-only review of the immutable sources at `base-edition`; original files and earlier reports are preserved. New checks are under `../replays/angular/`.

## Conclusion

**The previously named local angular/regression foundation issues are now closed under the global contact hypotheses and the separately audited T134/S98s interfaces.** The required pressure-independent parts of V117, V119, R161, R164, R165 and R176 have direct derivations below. B147's damping follows from the same ordinary stability and matrix compression. The standalone Gauss estimate `EG≤.62 EK` has a new independent exact certificate in all tangent dimensions. The cap's required exterior roof is independently checked through S98zzn, the lower stochastic comparison, R240 and all four B158 chords.

There is one supplement repair: S98zzq's third rank envelope `da²≤3.50−2.50y` was not present in the corrected R184a replay. Its defining polynomial has now been added and passes, with minimum `.014058655714605` on the corrected partitions. No theorem constant or hypothesis needs changing. The earlier obsolete S98zzp replay and unused output sentinels remain historical as documented in `angular.md`.

This closes the **inputs assigned to this module**, not the entire Gaussian theorem. Applying them still requires a genuine positive T133 contact with the stated smooth compact convex core and ordinary even stability, `b>0`, `b/2≤a<x_ref<b≤.38`, the fixed-hazard real-rank interpretation, and the exact T134 exterior loss. The global auditor reported T134 and S98s independently checked. Final R186–189 and transport/pricing estimates remain with their respective auditors. No accepted claim has been changed.

The odd regression used here follows from ordinary even stability; it does **not** additionally require a spare-line spectral gap. Other parts of the global assembly may require spare-line tests, and this observation does not authorize padding arbitrary fixed-dimensional minimizers.

## 1. Differential and moment identities, with parity

Use the outward convention `A=dν`, `H=u−b`, `u=x·ν`, `D=Δ−xᵀ·∇`, `L=D+1+q`, `q=|A|²`. Derivatives of tensor fields below are ambient component derivatives except in the explicitly intrinsic curvature quantities. Compactness permits weighted integration by parts. Codazzi and stationarity give

`div_γ A=∇H−A xᵀ=0`,

`Dν=−qν`, `Dx=−x+bν`, `Du=(1−q)u−b`,

`D A=(1−q)A−bA²` intrinsically.

The last formula is the Codazzi–Gauss Simons identity after substituting `H=u−b`; its `∇_{xᵀ}A` term is absorbed into D. Consequently, for `s=|A|` and `K=|∇A|²−|∇s|²`,

`Ds=(1−q)s−b s²χ+K/s`, where `χ=tr(A/s)³`.

Weighted divergence of `ν_j Πe_i`, followed by the product equations for `ννᵀ`, `xxᵀ`, and `xνᵀ`, gives

`F:=Exνᵀ=M+bS`, `Z:=EA²=Eqννᵀ`,

`Σ:=Exxᵀ=I−S+bF`, `Eqxνᵀ=M`,

where `M=EA`, `S=Eννᵀ`. Thus F is symmetric. S and M are positive definite on a full compact essential factor: the Gauss map supplies every normal direction, while `Av=0` almost everywhere would make `ν·v` constant, contradicting that fact. The covariance matrices used below are therefore invertible.

Central symmetry makes s, χ, u, A, ννᵀ and their fixed-coordinate matrix combinations even; ν and x are odd. This checks the parity of all fields entering the ordinary stability form. Here s>0 follows on the compact convex stationary core: H≥0 satisfies `(D−1)H=−q(H+b)≤0`; the strong minimum principle gives H>0 unless H vanishes identically, which is impossible for a compact hypersurface. Thus s>0. No positive lower bound on every principal curvature is assumed. The separate homogeneous Gauss-tensor extension described in `angular.md` also handles curvature zeros for that lemma.

## 2. V117's positive form and signed projection

Put `a=1/Eu`, `p=au`, `B=ab`, `Q=Eq`, `Λ=1−Q−B`. Then Ep=1 and `Lp=2p−B`. On even scalar fields let

`Qform(f,g)=E∇f·∇g−E(1+q)fg`,

`J(f,g)=Qform(f,g)+2Efg−B Ef Eg`.

Integration by parts gives `J(p,g)=0` for every even g. Writing `h=f−pEf`, which is centered, proves exactly

`J(f,f)=Qform(h,h)+2Eh²≥2Eh²≥0`.

In particular `J(1,1)=Λ≥0`; ordinary stability alone suffices. For centered f, `J(f,f)≥2Ef²`. These facts justify all scalar, vector and matrix Cauchy inequalities used in the cap notes by summing components.

To make the signed step explicit, let `z=1−p` and define the linear functional

`P(f)=Ef(q−p+B)+Var(p)Ef`.

Direct substitution gives `P(f)=−Qform(h,z)−Ehz`. Cauchy for the two positive forms `Qform` and covariance, followed by two-variable Cauchy, yields

`|P(f)|≤√(J(f,f)J(z,z))=√(ΛJ(f,f))`.

This is valid for signed f. For f≥0 the removed `Var(p)Ef` has the favorable sign. When θ=sχ is split into `s(χ−μ)+μs`, the two removed means add back to `Eθ≥0`; no positivity of the first summand is assumed.

For every even scalar or ambient matrix field v the Simons identity yields the ground identity

`J(sv,sv)=E[q|∇v|²−K|v|²+b s³χ|v|²]−B|Esv|²`.

The scalar angular derivative satisfies

`q|∇χ|²≤9(χ^(4/3)−χ²)K≤(4/3)K`.

The first inequality is Cauchy against the tangent derivative of α=A/s, using `α:∇α=0` and `|α²−χα|²≤χ^(4/3)−χ²`. Its sharp elementary maxima also give `9χ^(4/3)−10χ²≤1.08`. Thus the pressure-independent uncentered bound is

`J(θ,θ)/b²≤1.08k+E s³χ³/b≤1.08k+ζ/b`,

where `k=EK/b²`, `ζ=EtrA³`.

Finally let `Γ=A²−θA`, `z_G=E|Γ|²/b²`, `V_A=E|A−aΠ|²`. Expansion, without an estimate, gives

`bT=EΓ:(A−aΠ)+E(θ−a)(q−p+B)`,

`ζ/b=T+y−B(y+2L)`, `V_A=da²−1+B−b²L`,

where `T=Etr A(A−aΠ)²/b`, `y=a/b`, `L=Λ/b²`. Applying the preceding signed functional yields

`T≤√(V_A z_G)+b√(LJ(θ,θ)/b²)+BL`.

This is the exact source of the projection bounds; it does not inherit V117's numerical restriction `.10≤b≤.15`.

## 3. New independent proof of the .62 Gauss bound

The weighted identity `EG=−EP` and singleton expansion are proved in `angular.md`. Remove the angular-gradient-square term from that expansion and take `c=.62`, `ω=1`. The same endpoint transport applies, now over the full probability range `0≤w≤1` for **every** tangent dimension. The distinct-index coefficient is positive since `.62>1/3`.

`independent-gauss062.py` reconstructs the matrix minors from the previously independently authored matrix formulas with the angular coefficient set to zero. It adaptively subdivides only u, leaving w unsplit. Every cleared Bernstein coefficient is positive. The three minors require respectively 1, 5, 4 u intervals, and their minimum coefficients are

`.62`, `.001281593243330…`, `.000437886911862…`.

All cells and exact fractions are stored in `independent-gauss062.json`. This supplies a complete replacement for the otherwise missing V93 reference:

`EG≤.62 EK`

in all tangent dimensions, with no stability or pressure restriction. The already verified G170/G173/R269 estimates remain unchanged. In particular the cap's n≥51 case is not accidentally restricted to the R269 aperture d≤50.

## 4. V119/R176 radial identities and the two-center ground argument

Let `m=Es`, `v=Var(s)/b²`, `r=J(s,s)/b²`. The ground formula and the preceding third-moment identity give

`r=T−k+B(v−L)`.

Since `s−m=(s−mp)+m(p−1)`, positivity of J gives

`√v≤(√r+m√L)/√2≤(√r+√L)/√2`.

Here `m²≤Q≤1`. Substitution and `2√(rL)≤r+L` give, whenever B<1,

`0≤r≤(T−k)/(1−B)`, `0≤k≤T`,

`k≤T−(1−B/2)r+B√(Lr)−BL/2`.

For `t=√(1−B)`, exact algebra gives

`H_*:=E(s−t)²(s+t)/b²=tL−J(s,1)/b²≤L+√(Lr)`.

These are the range-independent parts of V119 and R176. The denominators `1−B` and `2−1.25P` are positive on every cap aperture.

For an angular center c′, the scalar inequality

`s³≤1.25s²+(s−t)²(s+t)`, `0≤t≤1`,

follows because the remainder is `(1.25−t)s²−t²s+t³`, with nonpositive discriminant. If `χ(χ−c′)²≤h0`, the ground identity and any independently proved angular pair `(ω,c0)` give

`J(s(χ−c′),s(χ−c′))/b²≤c0 k−ω z_G+b h0 H_*+1.25b Eq(χ−c′)²/b²`.

First take the s-center `c′=E(sχ)/m`, so the field is centered; this bounds its q-weighted variance by the right-side budget divided by `2−1.25b`. Then take the q-center `μ=Eqχ/Q`, which minimizes that variance, and apply the ground identity once more. Finally use the triangle inequality in J for `sχ=s(χ−μ)+μs`. This proves the R162/R165/R176 two-center inequality, including its factor 2 and the common angular budget. It does not reuse two independent copies of the same derivative cost.

The lower bounds on both centers are also valid. Pointwise moment Cauchy gives `Hχ≥s`. Hölder and Cauchy imply

`μ≥a m³/[(1−B)Q]≥a m³`,

`E(sχ)/m≥a m/(1−B)≥a m³`.

For c′∈[0,1], the maximum of `χ(χ−c′)²` is bounded by `max((1−c′)²,4(c′)³/27)`. These facts justify the `.84`, `.815`, `.90`, `.80` and analogous improvements where their stated m,a lower bounds hold.

The high-s damping localization used in S98zzo is equally range-independent. The ordinary dimension inequality in `cap.md` gives `H≤√d s≤2s/b`. With a≤b and s≥1,

`tr A(A−aΠ)²≤s³−2as²+a²H≤s³`.

For s>1.09, `(1−2.09/(1+s))s³≤(s−1)²(s+1)≤(s−t)²(s+t)`; below 1.09 the damping multiplier is already nonpositive. Hence

`T≤2.09 W(1)/b+bH_*`.

No conclusion from the old `.15` or `.20` numerical pressure bands is used here.

## 5. Ordinary stability supplies the regression and matrix damping

For odd f with `E(fν)=0`, the components of fν are even and centered. Their ordinary stability sum is

`E|∇f|²−Ef²≥0`.

For arbitrary odd f, set `w=E(fν)` and subtract `x·F^(−1)w`. The residual satisfies the preceding orthogonality. Since `(D+1)x=bν`, expansion gives the exact positive form

`Bodd(f,f):=E|∇f|²−Ef²+b wᵀF^(−1)w≥0`.

Applied to ν and polarized, it yields

`Rmat:=Z−S+bSF^(−1)S≥0`.

This proves S98zze's odd regression without a new spectral-gap or spare-line assumption. Write `Z0=S−bSF^(−1)S`. If `Z≤cM` and bc<1, conjugation by F^(−1/2) shows

`(Y−cI)(I−bY)≤0`, `Y=F^(−1/2)SF^(−1/2)`.

Because `I−bY>0`, every eigenvalue of Y is at most c. Thus `S≤cF`, and also `S≤Z/(1−bc)` and `S≤cM/(1−bc)`.

The ordinary affine-vector test gives

`(2+X)F²−bF−b(FS+SF)≥0`, `X=1−Q`.

Invert the positive Lyapunov map using `H=2∫₀∞e^(−tF)Ke^(−tF)dt`; this is legitimate since F>0. It follows that

`F≥b(I+2S)/(2+X)`, `M≥b(I−XS)/(2+X)`.

This proves the directional version used in R164, not merely its restriction to eigenvectors of F. Combining with `S≤cM/(1−bc)` gives

`M≥bI/[2+X/(1−bc)]`.

The position-normal Gram matrix also gives

`Σ−FS^(−1)F=I−(2+b)M−(S−M)S^(−1)(S−M)≥0`,

hence `M≤I/(2+b)` and `M²≤S`. These are the chord and normal estimates used in the directional tests.

Define, for D<M/b,

`Kmat(D)=(M(M−bD)^(−1)M−M)/b`.

Then `Kmat(Z0)=S`; inverse monotonicity gives `Kmat(Z)≥S` whenever M−bZ>0. Direct expansion gives the exact identity

`Wcal:=b tr[(Z−aM)(M−bZ)^(−1)(Z−aM)]`

`=Λ+(1−B)²tr(Kmat(Z)−S)≥Λ`.

T134's already checked Schur compression at t=0,1 implies

`bT≥tr[(Z−aM)M^(−1)(Z−aM)]`,

`W(1)≥tr[(Z−aM)(M+Z)^(−1)(Z−aM)]`.

Using `Z≤cM` in both inequalities proves, in fact, the slightly stronger necessary bounds

`L≤T/(1−bc)`, `W(1)/b≥(1−bc)L/(1+c)`.

The historical factors `1/(1−b⁴)` therefore only weaken valid inequalities. With exterior roof E0=`x_ref/b−y`, the exact loss gives

`[b+ω(1−bc)/(1+c)]L<(b+ω)E0`.

This is B147's damping budget with the actual roof. It yields the corrected `2.213 E0` and later `1.969 E0`, `1.723 E0` ceilings by their stated parameter bounds. The initial S98zzo c estimate uses only the non-inverse compression; it establishes bc<1 before these inverse formulas are used, so there is no circular positivity assumption.

The inverse tangent satisfies

`Kmat(Z)−S≥FM^(−1)Rmat M^(−1)F`.

If `Sym(SM^(−1))≥m0I`, then the minimum singular value of `I+bSM^(−1)` is at least `1+bm0`; tracing gives the enhancement `(1+bm0)²trRmat`. This proves the normal-regression inverse factors used in S98zzq/R265/R266. The required matrix sandwiches were checked in `angular.md` and independently replayed by exact quartic signs in `independent-foundations.py`.

## 6. R161/R164/R165: the remaining tensor and directional interfaces

For `Bcal=A+θννᵀ=sW0`, `C=EBcal`, `V=E|Bcal−C|²/b²` and `vθ=Varθ/b²`, the ambient derivative decomposition gives

`q|∇W0|²=K+2G+q|∇χ|²`.

Apply the ground identity to Bcal and θ and subtract. It yields exactly

`j_B=2z_G+j+T+B(V−L−vθ)`.

Expanding `J(Bcal−C)` and decomposing C into its trace-free and scalar parts gives

`2V≤j_B+|C|²L+2|C°|√(Lj_B)+2(trC/n)(bL+√(Lj))`.

The scalar part uses `tr Bcal=u−b+θ` and `J(u,1)=0`. Since C≥0, its trace has the correct sign. These are the two identities (161.2), valid throughout the cap aperture. The exact recombination in S98zzp/r has now also been reconstructed with fractions: its resulting `(V_A,L)` coefficients are respectively

`(1.259822299895…,3.434270438024…)`,

`(1.242218281313…,2.896577172036…)`.

Both lie below the printed `(1.26,3.45)` and `(1.244,2.90)` ceilings; the retained k,z,r coefficients are strictly negative. See `independent-foundations.json`.

R164's tangent floor follows directly from the preceding directional matrix inequality and position-normal Cauchy:

`t_e≥b(1+2S_e)/(2+X)`, `t_e²≤S_e(1−S_e+bt_e)`.

First substitute the former into the latter to obtain a coarse lower bound on S_e. Substitute that coarse bound back into the denominator to obtain `S_e≥b²/(2+X)²` on the stated apertures. This gives

`M_e/(1−S_e)≥b[1+(1−X)S_e/(1−S_e)]/(2+X)`.

The constants `.480`, `.486`, `.4876` used later follow with their displayed Q/b bounds. This is a bound relative to `I−S`, sufficient for the per-axis tangent compression; it is not silently substituted as a stronger absolute M floor.

For R165's absolute operator estimate, fix e and put `t=eᵀZe`, `r_e=EA_ee²`, `F_e=(ν·e)²+A_ee²/q`. Then `0≤F_e≤1`, `r_e≤t`, `EqF_e=t+r_e`. Projecting `Πe⊗Πe` orthogonally off A gives

`t≤b[√(.62k)√(1−EF_e)+√(Y r_e)]`.

Splitting Es over F_e and its complement yields an angle comparison. If `t>b²v`, it gives

`√(1−EF_e)≤√((1−b²v)(1−t−r_e))+b√(v(t+r_e))`.

To check the replacement Q→1, the angle is `arcsin√((t+r_e)/Q)−arcsin√(b²v/Q)`. Its derivative in Q is negative when t+r_e>b²v; hence its cosine increases. Increasing b²v below t also increases the upper bound. The later endpoint test in r_e is justified by the stated derivative comparison, and dividing by t at fixed r_e/t makes the bound decrease with t. Thus the original operator argument has no hidden monotonicity reversal.

For the generalized eigenvector projections, the M chord

`M²≤(U+gb)M−UgbI`

implies `1/t≤[(U+gb)/c−R]/(Ugb)` whenever `Ze=c_*Me`, c_*≥c, `R=|Me|²/t`. Also

`|E(sA)e|/√t≤m√R+b√(v(1−R))`.

These prove the chord and covariance replacements used in S98zzp/r/t. Together with (K.1), already reconstructed in `angular.md`, they close the V107/V130-style operator interface without importing the older pressure-specific numerical tables. V118's old ambient-variance rank bound is not needed: the corrected tangent-slot proof T157 and R184a is the applicable route.

The S98zzf angular-covariance estimate also checks directly. For any constant skew K, `div_γ(AKν)=0`. Hence the gradient of `g=νᵀC0ν−EνᵀC0ν` may be paired equally with `2AC0ν` and `2AC0ᵀν`. Combining that identity with `Dg=2[C0:A²−q(g+c0)]` and Young gives

`32(E|∇g|²−Eqg²)≤48tr(C0 Z C0ᵀ)−16c0 Eqg−28c0²Q`.

This is exactly (F.1), including the transpose positions. For `C0=SF^(−1)−aI`, expansion gives the signed relation

`d_g=Γ+Bρ−ΛD−b tr(CRmat)/Λ`.

The lower bound on Sym C therefore gives the printed upper bound on d_g. This closes the angular covariance entering the normal tilts rather than assuming it from a prior pressure band.

## 7. Exterior clocks and the fixed-hazard roof

### S98zzn: an analytic replacement for B119's upper-ratio computation

I checked S98zzn's conditional beta law, positive coefficient comparison, scaling integration by parts and both moment/Jensen steps. Important details are as follows. On the cone 0<t<z with density proportional to `t^(j−1)(1+at)^(−2)e^(−Ψ(z))`, dilation has score `U=zΨ′+2p(t)`, n=j+1. Therefore

`EU=n`, `VarU=EDU≤2n`, `Cov(z,U)=Ez`,

so `Ez²≥(1+1/(2n))(Ez)²`. The conditional integration identity gives `E[t|z]≤(j/n)z[1−p(z)/10]` for j=2,3. The coefficient comparison proving it is positive term by term; its k=0 value is exactly j/[(j+1)(j+2)].

The moment inequalities `Ez⁶≤8Ez⁴` and weighted Jensen give `Ez⁴/Ez²≤6/[2−p(3)]<2.05²`. Cauchy gives `Ep(z)≥a(Ez)²/(Ez+aEz²)`. Consequently the stated bound (N.2) follows. Its right side increases in both moments: the possibly negative v derivative has magnitude at most `2.5a²<1`, whereas its positive coefficient exceeds one. Under the contrary assumption, the final difference is exactly

`a/60+71a²/150+697a³/1500`

after multiplication by positive denominators. `independent-exterior.py` checks that algebra exactly. Thus for all `0<a≤b≤.38`,

`I2/I1<2/√7<.756`, `I3/I2<1`.

Combining with the already checked T134 Jensen/exterior-loss identity yields the desired damping at W(1). This avoids depending on B119's longer upper-ratio quadrature certificate altogether; it proves a stronger aperture.

For the lower bound, the density ratio to `t e^(−2Pt)∫_t^∞e^(−z²−Pz)dz` increases when a≤b≤P. The comparison mean is the T134 formula using F(P), F(3P). Exact integrated Taylor series, a positive-exponential remainder bound, Machin pi bounds and outward square roots independently give

| P | comparison mean lower bound | required bound |
|---|---:|---:|
| .38 | .586944271079… | .586 |
| .35 | .597920445896… | .597 |
| .254 | .635227077191… | .630 |

This verifies the lower input to S98zzo, corrected S98zzp and R184. In particular no `.35` statement is extended to `.38` without replacement.

### R240: Rayleigh transport, with the normalized measure checked

Put `w=√(2I_c(t))` and `J=dt/dw`. Jensen in `2rdr/t²` gives `w²≥t²/(1+2ct/3)`, hence

`J≥√(1+(cw/3)²)+2cw/3`, `(logJ)′≤2c/3`, `t≥w+cw²/3`.

Writing `H=e^(−bt−(t²−w²)/2)J` gives

`−(logH)′≥b−2c/3+cw²+2bcw/3≥(2b/√3+2bc/3)w`

because `c(b−2c/3)≥b²/3` on b/2≤c≤b. Thus the **normalized** probability with density `w e^(−(2−bc)w²/2)H` is dominated by a Rayleigh law with parameter `d=1+.514b`. The likelihood ratio decreases; replacing only an unnormalized integral would not suffice.

The reciprocal chord gives `A(t)≤w³/3−cw⁴/[6(1+2cw/3)]`. The resulting directional factor is increasing in w and is enlarged by replacing c≥gb with gb. Jensen for the reciprocal under the w³ tilt gives the printed Rayleigh moment estimate. The rational bounds on sqrt d and sqrt pi have the required directions. I independently formed the final polynomials for `(g,κ)=(1−b²,3−b)` and `(.5,3−1.90b)` and checked Bernstein signs on both closed intervals `[0,.19]`, `[.19,.38]`. Their smallest coefficients are respectively `0.009170249980849584…` and `.00260833333…`, strictly positive. Thus the required derivative `x′(b)>3−b` holds on the near-diagonal aperture.

The geometric guard is valid: along the closed rank-k chord, S98s's bounds and the real-rank identity imply

`x/b≥[√(1+b⁴/4)−b²/2]/(1+.413b²)≥1−.913b²≥1−b²`,

and `x≤1/√k≤b`. Hence the stronger R240 case applies throughout the entire integration segment, not just at its endpoint.

### B158 and the actual numerical roof

`independent-four-ties.py` checks all k=13,14,15,16 rows by direct integrated Taylor polynomials for chi CDFs and densities, with a new Machin enclosure and exact rational arithmetic. It reuses the earlier cap auditor's independently derived integration helper, not the B158 BigInt program. All quantile brackets, decreasing-density conditions, opposite crossing signs, pressure brackets, endpoint reciprocal radii and lower angle ratios pass. The smallest density signs, in k=16,15,14,13 order, are

`9.17377550465e−10`, `6.42760336853e−10`, `6.95431445084e−10`, `4.50569605118e−10`.

For the 16/17 chord, integrate R240 backwards from the upper endpoint and use the independently checked bounds `b_k>.25341390`, `x_k<.24988991`, `b<.25341739<.25342`. The resulting roof

`3−b/2+[.24988991−3(.25341390)+(.25341390)²/2]/b`

increases over the relevant interval; at `.25342` it is

`.9861363118799029…<.98614<.987`.

The derivative check and last comparison are exact fractions in `independent-exterior.json`. This supplies the complete roof needed for S98zzp/R184/R265/R266. B120's separate global `.118b²` saving is unnecessary for this cap route. Its actual-roof spending step is exactly T134's loss and was proved in §5; its monotonicity x/b follows from differentiating D at fixed hazard and `Eμ(1/t)≥1/ω`, with ω<1. No unverified baseline-margin claim is used to enter the cap aperture.

## 8. Supplemental checks and exact remaining boundary

New finite checks, in addition to those already recorded in `angular.md`:

- `independent-gauss062.py/.json/.log`: all-rank `.62` Gauss bound, complete singleton certificate.
- `independent-foundations.py/.json/.log`: frozen-radius tilt quadratic discriminants; R245/R247 matrix sandwiches; S98zzq's full affine tilt endpoint and `.125` mixed coefficient; both R265 positive slopes; recombination of S98zzp/r's variance budgets.
- `S98zzq-rank-supplement.js/.log`: fills the missing third rank-envelope polynomial using corrected R184a inputs. The new minimum is `.014058655714605`. Two trailing `99999` entries remain unused sentinels, not certificate outputs.
- `independent-exterior.py/.json/.log`: S98zzn's final identity, R240's two polynomial signs, three stochastic lower means and the exact `.98614` roof.
- `independent-four-ties.py/.json/.log`: every B158 tie and roof datum used here.

All these checks completed successfully. The original `B158-ties.cjs` was inspected and saved but its slow redundant run was stopped after the independent Python check completed; its log explicitly records that no success is claimed for that run. Fetch provenance for R240 and B158 is added to `provenance.json`.

The remaining assumptions are now global assembly assumptions, not missing local lemmas: existence and regularity of the actual contact, its orientation/support/real-rank aperture, the exact T134 geometric exterior identity and scalar concavity, and S98s's ordered rank/chord bounds. The cap's final transported comparisons and R186–189 contradictions must be combined with their own audits. The older numerical conclusions of V117/V118/V119/V130 outside their stated bands have never been imported into the high-pressure chain. Under those global interfaces, this module finds no unclosed angular, regression, damping or roof implication required by the rank-48 chain.

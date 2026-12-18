# Odd spectral inputs for k=16, effective n=17–27

Audit date: 17 December 2026. Sources are the audit's pinned reference `base-edition`. Scope: R273, R274, R275, R278, R281–283 and R288, their ordinary-stability derivations, coordinate-plane compression and low-mode fractions. The knot index is k=16 throughout; effective dimension is n and tangent dimension is d=n−1. None of these spectral lemmas alone excludes a contact.

**Verdict: the spectral chain and consumed low-mode fractions pass after one explicit correction to R282.** R282 is not correct as written in its small-curvature polynomial. The missing factor is repaired below, and the corrected signs remain strictly positive. No downstream spectral constant or scalar certificate needs changing. The contact-aperture hypotheses are separate inputs being checked by `mid13`; the V190–208 frame and final scalar tests are owned by `tie16` and were not repeated here.

## Required correction to R282 §1

In the small-curvature branch, the added tangential term is

`xi T^2 |X|^2 = xi T^3/.6 − xi T^2 u^2/.6`.

Thus after the first part is added to K, the bracket multiplied by `T u^2` loses `xi T/.6`, as R282 itself says. Clearing that bracket by `u0^2 T^2 D2` therefore requires

\[
\mathcal Y_{\rm corrected}=
\left[\frac{(u_0-.254)^2}{d}+\frac{u_0^2}{d^2}
       -\frac{\xi u_0^2T}{.6}\right]T^2D_2
 -(u_0T/d+.4u_0+.0635\delta T^2)^2.
\]

The supplied expression omits the factor `u0^2` from its negative xi term. Here `u0=1.375>1`; omitting it understates the adverse term. Replace Y by the corrected expression also in

\[
\mathcal P_{\rm corrected}
 =(K+\xi T^3/.6-.6)T D_2+\mathcal Y_{\rm corrected}.
\]

Exact rational expansion gives these minimum coefficients after the stated substitution `T=(r+s z)/(1+z)` and clearing the degree denominator:

| Interval | corrected Y, degree 5 | corrected P, degree 6 |
|---|---:|---:|
| [8,20] | 2.402256478980927… | 1.264671088389867… |
| [20,47] | 5.934987540573068… | 13.51159965069488… |

All are positive. Convenient replacement strict lower bounds are respectively `2.40, 1.26` and `5.93, 13.51`. The original numerical minima for these two polynomials must be updated. The rest of the R282 pointwise proof and its final spectral coefficients are unchanged. The exact check is in `../replays/low/16/spectral_exact.py`; a standalone replacement note is `../replays/low/16/R282-correction.md`.

The checked R282 source has SHA-256 `c3829cc434fe1a5befc947abc3ef3b4585bae2f72c1ebc33f3e77c641a93beda`. It remains untouched. R283 (`7005cf45206c7c6cd54ee004b3129f693fda4139e5564feb6014fe4de31b0185`) independently gives a stronger n=22 upper-mode gap and does not use R282, so there is also an available bypass. The direct correction is simpler and preserves the existing dependency graph.

## Analytic verification

### Ordinary stability and the whole low eigenspace

R273 chooses f in the full span of the first n+1 odd modes, subject to n linear centering constraints on `h grad f + f nu/4`. There is a nonzero choice; it need not be an eigenfunction. Its normalized ambient components are even and centered, so ordinary even stability applies componentwise. The weighted Ricci tensor is `I−bA−A^2`; the normal slot in the derivative of a tangential gradient contributes the additional A² term. This gives the stated Bochner identity and cross term. The remaining curvature matrix is nonpositive because `A²<=qI`, `A²<=HA` and `h^{-1}>=u`.

For the regularized reciprocal weight the two pieces of R273 (273.3) agree in the form sense. Above the cutoff the exact tangent remainder is `((m−2/D)t−1)(1/t−1/D)^2`; its coefficient exceeds `3D/28`. Below the cutoff, where the derivative vanishes a.e., replacing t by zero gives the required weaker upper side. Square completion absorbs the mixed g-gradient with the stated coefficient. The cutoff is Lipschitz, and only first-order forms are used, so no unaccounted surface term occurs.

The identity

`E[t |grad f|²] = d + b E[u f²] + E[t f (L−I)f]`

follows by integrating the product rule for t f². It is a gradient-moment identity; replacing it by an identity for `E[t f²]` would be wrong. The compression bound holds for every unit vector in the same low span: ambient tangent-normal Cauchy gives `|E[(t−d)v²]|² <= C E[t v²]`. Solving this quadratic bounds the compression of multiplication by t about `(d+C/2)I`, without simultaneous diagonalization. Since `(L−I)f` is in that span, the subsequent mixed use is valid. The spectral weights are handled explicitly, including the possible lower endpoint 0 for L; no unproved first-mode floor enters R273.

The R273 signs and compression ceilings pass exactly for every `d=16,…,26` needed here. Its application to the normal-regression estimate in S98zzv §4 is also sound: the position plane is strictly negative for L−I, since its form is `−bF`; its projection onto the n negative modes is an isomorphism. Choosing a normal-plus-position combination in the high space, bounding its form above by the Schur maximum and its norm below by the regression minimum, gives the whole-matrix comparison. No single function is assumed to satisfy extra constraints accidentally.

### Discounted and curvature-averaged lifts

R274 and R275 retain the curvature matrix rather than dropping it. For `T=u²+.6|X|²`, direct differentiation gives

`T² |grad h|² <= (.6+.4uk)²(1−u²/T)/.6`.

In the large-curvature branch, concavity of the principal-curvature polynomial reduces the matrix lower bound to its endpoints; `k<=u−b` and `k>.45 sqrt(T)` give the printed ratio. At `T=u²`, the gradient term vanishes and the comparison is interpreted by continuity. In the other branch, Cauchy in the remaining d−1 curvature slots gives the exact quadratic lower bound on q. The square-completion denominator is at least .6. R275's two v-regions are covered by an endpoint minimum and a completed square, respectively; all required signs for d=17,…,26 were checked exactly.

The discounted gradient identity in R274 §2 follows from pairing the position drift with f² and fg. The middle expectation is bounded by tangent-normal Cauchy, and the remaining `E[(2s f−g) X.grad f]` is paid by the same tangential discount. Spectrally, `E g²<=rho e`, `E grad f.grad g>=beta e`, and `E|grad g|²<=beta rho e` are valid because all eigenvalues lie in `[beta,lambda]` and `beta>lambda/2`. These inequalities hold for the full chosen low space. The final quadratic discriminants pass for R274, R275, both R278 rows and R281's extra row.

R278's integrated curvature budget has the correct sign. Testing the log-support equation against `|grad f|²`, then using weighted Bochner, proves `E[C |grad f|²]<=0`. A positive multiple of C may consequently be included in the lower matrix comparison without spending an extra stability budget. The small-T, large-T and two intermediate curvature branches exhaust the domain. The intermediate small-curvature polynomial is obtained by minimizing the scalar quadratic at `r>=1/d`; its positive Y permits replacing u² by u0² after minimization. The analogous step in R282 is precisely where the correction above is necessary.

Exact checks cover R278/R281's transformed H,Y,P polynomials, the exceptional negative-linear-coefficient case, the cutoff/tail signs and absorption ratios. They also cover every other R282 branch, its corrected intermediate branch, and its unchanged spectral closure.

### R283 and R288

The over-rotated lift changes only the normal coefficient to `r/4` with `r=1.008`. Its cross term and pure normal cost acquire factors r and r², respectively. In the large-curvature branch the extra `.008 sqrt(T)` gives the uniform eta margin; the minimization in k is at an endpoint because that scalar expression is concave. In the other branch the displayed polynomial P(T,v) is concave in `v=u²`, so its two endpoint checks suffice. At the lower v endpoint the cubic in T−9 is positive by `a0>0`, `a1>0`, `a3>0`, `4a1a3−a2²>0`. All six rows d=21,…,26 pass exactly. Their spectral discriminant clearances decrease to about `1.34993e−5` at d=26, still strictly positive.

The original floor .81, not any later improved floor, is used to prove these upper-mode gaps. It follows directly from the ordinary odd Schur form and `N<=.73F`, giving `lambda1>=1−.73b>.81`. The R283/R288 proof does not use R278/R281/R282 spectral conclusions, so there is no bootstrap cycle.

### Position-plane fractions

R281's matrix argument was checked directly. From the low/high spectral decomposition,

`Z−N >= (1+sigma−beta) nu*Pplus nu − (1−beta)N`.

Adding the normal Schur term and completing the matrix square gives (281.2). Replacing the positive residual operator by its trace and F by its operator norm is valid. The exact position equation then bounds `||Pplus Y||` by `b||Pplus nu||/sigma`.

For a function orthogonal to all position coordinates, put `U=Y Sigma^{-1/2}`. This is an isometry onto the position plane. The square n-dimensional operator `Pminus U` has least squared singular value at least `1−||Pplus Y||²/s0`. Equivalently the norm of the low projection on the orthogonal complement is at most `||Pplus Y||²/s0`. Combining this fraction with the two spectral floors gives (281.3). The same argument applies componentwise to the least-squares field H0 because `E[H0 Y^T]=0`. A position-orthogonality assumption cannot be replaced by normal-orthogonality here.

The first-mode bootstrap is also legitimate: `Pminus Y` is square, hence its adjoint has the same least singular value. Test the exact position equation against a unit first eigenfunction and use the normal covariance norm. Every claimed floor and projection loss below passes exact rational arithmetic.

## Values actually consumed

The following are spectral conclusions conditional on the separately audited aperture endpoints. The n=17–20 projection norms are the direct displacement bounds; the later rows use R281's residual Schur price.

| Effective n | Input upper-mode gap | certified coordinate-orthogonal bound or loss | Consumer |
|---:|---:|---:|---|
|17|1.50|gap >1.49411855|S98zzza / S98zzzb use 1.494|
|18|1+16/29|gap >1.53918795|S98zzzc uses 1.538|
|19|1+16/30|gap >1.51480246|S98zzzd uses 1.51; R278's stronger row is optional here|
|20|1.54|gap >1.51579195|S98zzze uses 1.51|
|21|1.54|gap >1.53518072|S98zzzf uses 1.525|
|22|1.546|gap >1.54052704 at R282 inputs|S98zzzg uses the sharper aperture fraction below|
|23|1.58|loss <.005592111 <.00562|S98zzzh|
|24|1.57|loss <.006497315 <.00653|S98zzzi|
|25|1.56|loss <.007473471 <.00751|S98zzzj|
|26|1.55|loss <.006247023 <.00628|S98zzzk|
|27|1.54|loss <.006917612 <.00695|S98zzzl|

For n=22 the moving spectral split needs `q0<.00784`, not just the constant gap. Its actual inputs are S98zzzg §1's **Gamma<.0118**, `||aM||<.465`, and `Sigma>.837I`; with these the exact bound is `q0<.007835330237702`. R282's coarser residual .0122 by itself would not prove .00784. The sharper input is explicitly present in the consumer and has been flagged to the aperture auditor. For n=23–27 the table records `(lambda−beta0)q0`, not q0 itself; this distinction is retained in the consumer formulas.

## Imports, files and verification boundary

The source filenames are:

* `R273-RECIPROCAL-LIFT-SPECTRAL-TANGENT.md`, `R274-TANGENTIAL-DISCOUNT-N17.md`, `R275-DISCOUNTED-LIFT-N18-48.md`.
* `R278-CURVATURE-AVERAGED-RECIPROCAL-LIFT.md`, `R281-NORMAL-DEFECT-POSITION-COMPRESSION.md`, `R282.md`, `R283.md`, `R288.md`.
* Preceding interfaces: `S98zzv.md` (two z's: odd spectral regression), `S98zzt.md`, `S98zzza-ODD-GAP-CENTERED-FRAME-K16.md`, `B185-N19-HEAVY-NORMAL-APERTURE.md`, `R279-WEIGHTED-NORMAL-WIDTH-ODE.md`, `R280-COUPLED-RECIPROCAL-APERTURE-N21.md`, `R287.md`, and the dimension-specific S98zzzc–l consumers.

Do not substitute the later `R273-reflection`, `R275-tilted-reflection`, `R278-one-line`, or `S98zzzv` skew-cancellation notes merely because their labels are similar.

`mid13` owns the contact-aperture evidence, including S98zzt/R279/R280/R284–287/R289 and the n=17/S98zzzg refinements. The spectral proof needs those estimates as hypotheses; this report does not turn their stated constants into independently established geometric facts. The basic contact construction and ordinary/spare-line applicability remain with the global audit. The spectral lifts themselves use ordinary even stability; spare-line hypotheses can enter through the supplied apertures.

Two new exact scripts and their logs are under `../replays/low/16/`: `spectral_exact.py` reconstructs the lift polynomials and final quadratic closures, including corrected R282; `projection_exact.py` checks all floors, high-position norms, coordinate-orthogonal gaps and consumed low-mode fractions. All assertions pass. These were new computations within this audit's ownership; the final contact scalar signs and frame matrix certificates were not repeated. No missing source file remains for this spectral scope. No accepted claim or frozen source was edited.

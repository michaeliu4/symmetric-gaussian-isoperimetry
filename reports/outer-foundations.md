# Shared variational foundations of the outer phases

17 December 2026. Independent analytic derivation for the outer rank-three through rank-eight phases. Numerical witness tables and their sign replays are being checked separately; this report does not report those replays as passing.

## Verdict

**The audited analytic foundations pass in their stated compact convex, stationary and ordinarily even-volume-stable settings.** The signed variance conversion in V067, the V069 angular gauge, the signed-support identities, and the noncommuting interpolation all have the required signs. The retained exterior-curvature estimate in R115 follows from a short general integral argument given below; this makes the missing separately named R109 text unnecessary for this implication.

The restrictions are essential: the support tests need their actual interior ratio P/m, and R115 needs its separate lower exterior-hazard bound. No spare Gaussian direction, half-value equality, projective classification, or pointwise curvature cap is used in these arguments. Their scalar coefficients still need the separately running replay checks.

## Source identification

The campaign numbering is not the filename numbering. In this checkout:

- V067 and V069 are `replays/outer34/V067-CHI4-COMPLETE-RANK-TEN-CONTACT-EXCLUSION.md` and `V069-CHI4-RANK-SIX-CONTACT-EXCLUSION.md`; copies also occur in other replay folders.
- R097–102, including the requested R098 and R101a, are sections of `src/R099-100-SHIFTED-COVARIANCE-PRICES.md`.
- R094's signed-support argument is labeled **R95** inside `src/R094-CHI4-ADVERSE-NORMAL-CURVATURE-AND-SHORT-SUPPORT.md`. R104 is in `src/R103-104-CHI5-NECESSARY-APERTURE.md`.
- The relevant R115 is in `src/R114-115-CHI6-SHARP-SUPPORT-AND-HAZARD-PRICES.md`, also copied under `replays/ten`. It is **not** `R115-PROJECTIVE-THREE-SPHERE-GAUSSIAN-COMPARATOR.md`.
- No separately named R109 proof occurs in `pr-paths.txt` or the supplied sources. R115 refers to its mechanism and recurrence. Section 6 below supplies the full needed mechanism independently.
- S80's noncommuting foundations are in `src/S091-LOEWNER-SCALAR-REDUCTION-FOR-ANGULAR-TENSOR.md`. I also read the related R096, R105/R101a, R110 and V069 replay field definitions to check conventions and the nonnegative pressure-reserve coefficient.

Use n for essential ambient dimension, d=n−1 for tangent dimension. A phase called chi-four, for example, can test cores of dimension six or ten; these are different parameters.

## 1. Ordinary tensor identities and R098 interpolation

Write Dγ for the weighted surface Laplacian and N=Eννᵀ, T=Exνᵀ=EA+bN, U=Eu, C=3−Eq, D=(C−2)/b. For a smooth compact convex core, N and T are positive definite. The ordinary drift identities are
\[
 D_\gamma x=-x+b\nu,\quad D_\gamma\nu=-q\nu,
 \quad E xx^\top=I-N+bT.
\]
The first two give the last by integration by parts. Centered dilation gives
\[
 D\ge1/U+2\operatorname{Var}(u)/(bU^2).
\]
The odd vector residual \(h=\nu-NT^{-1}x\) has E hνᵀ=0. Hence its components times the normal components are admissible even, mean-zero tests. Summing their ordinary stability forms gives
\[
 0\le Eq-1+b\operatorname{tr}(NT^{-1}N).
\]
Thus, with B=T⁻¹ᐟ²NT⁻¹ᐟ²,
\[
 \operatorname{tr}(TB)=1,\qquad \operatorname{tr}(TB^2)\ge D.
\]
No added-coordinate stability is used.

Schur applied to the covariance of x and ν yields
\(T^{-1}\succeq B+B^{-1}-bI\). The centered even vector tests \((x\cdot e)\nu-Te\) give
\[
 C T^2\succeq b(T+TN+NT).
\]
After congruence by T⁻¹, applying the positive inverse of the Sylvester map with coefficient N+I/2 gives T≽b(I+2N)/C. A further congruence yields T⁻¹≼(C/b)I−2B. Consequently, on a strip 0<b₀≤b≤b₁<2,
\[
 L=(DI+2I/b_0-2B)^{-1}\preceq T\preceq
 G=(B+B^{-1}-b_1I)^{-1}.
\]
For a spectral value z of B, put l=(D+2/b₀−2z)⁻¹ and g=(z+1/z−b₁)⁻¹. The feasible interval is exactly
\[
 3z+1/z-b_1-2/b_0\le D.
\]
The denominators are positive there because b₁<2.

Now fix any real shift ζ and put K=I−ζB. In a B-eigenbasis,
\[
 \operatorname{tr}(T-\zeta N)^2
 =\sum_{ij}K_iK_jT_{ij}^2
 \le\sum_{ij}|K_iK_j|T_{ij}^2.
\]
Apply trace interpolation to Y=|K|¹ᐟ²T|K|¹ᐟ² between the diagonal matrices |K|L and |K|G. The inequality
\(\operatorname{tr}[(Y-|K|L)(|K|G-Y)]\ge0\)
uses only that both factors are positive semidefinite, not that they commute. It gives
\[
 \operatorname{tr}(T-\zeta N)^2
 \le\sum_i K_i^2[(l_i+g_i)T_{ii}-l_i g_i].
\]
The linear term in the shifted square is exactly −2ηΣK_iT_ii; no absolute value is inserted there. This is the required safe treatment of indefinite K.

At fixed D the g-endpoint is the scalar test (98.1). At the l-endpoint substitute z=(D+2/b₀−1/l)/2. Then l(1−ζz) is affine in l, while lz is affine and lz² is affine plus 1/(4l). Thus the endpoint test is convex in l whenever its square coefficient is nonnegative and δ≥0. Its maximum occurs at a spectral endpoint, where l=g. Linear interpolation handles the actual diagonal entries T_ii. Summing uses ΣT_iiz_i=1 and ΣT_iiz_i²≥D with the correct sign −δ in the final inequality.

This proves R098, including indefinite or singular K. V067's additional B(U−U_c) is affine in the diagonal entries and C(D−.4) is constant at fixed D, so the same proof covers (67.2). Affinity in D justifies checking the upper D-bound and its lower bound, including a piecewise maximum with a constant floor.

## 2. V067's signed support-variance conversion

Let Δ=U−U_c and η=(U_c−ζ)/n. The exact traceless identity is
\[
 \|T-\zeta N-\eta I\|_F^2=a_\zeta+\Delta^2/n.
\]
Assume the scalar spectral certificate gives
\(\Lambda\|T-\zeta N-\eta I\|^2\le A+B\Delta+C(D-.4)\),
where C≤0. Since bU²≤b₁U_*²,
\[
 CD\le C/U+\frac{2C}{b_1U_*^2}\operatorname{Var}(u)
 \le C(2/U_c-U/U_c^2)+\frac{2C}{b_1U_*^2}\operatorname{Var}(u).
\]
The second inequality reverses the tangent inequality for 1/U because C is nonpositive. Subtracting the exact trace square therefore gives
\[
 \Lambda a_\zeta\le A+B\Delta+C(2/U_c-U/U_c^2-.4)
 +\frac{2C}{b_1U_*^2}\operatorname{Var}(u)-\frac\Lambda n\Delta^2.
\]
If C≥−Λb₁U_*²/(2n), this is bounded above by the expectation of precisely the polynomial B(u) in (67.1), since
\(E(u-U_c)^2=\operatorname{Var}(u)+\Delta^2\).

Thus the variance benefit is valid at every support value; there is no partition by the unknown mean. Both signs of C and its lower bound are necessary assumptions, and must be checked for each numerical row.

## 3. The degree-two observable and angular variance

For a strictly star-shaped body put x=rθ, L=rρ_n(r), t=r². Radial projection gives
\[
 E_\sigma f=P E[uf/L].
\]
The interior Gaussian second-moment identity and the boundary drift identity give
\[
 E_\sigma[\theta\theta^\top F_{n+2}(r)]=(mI-PT)/n,
 \quad E_\sigma[\theta\theta^\top Lt/(nu)]=P(I-N+bT)/n.
\]
The mixed observable \(f_\zeta=(1-b\zeta)(F_{n+2}-c_1)-\zeta(Lt/(nu)-c_2)\) therefore has
\[
 \Pi_2f_\zeta=-\tfrac{n+2}{2}P\,\theta^\top(T-\zeta N)^\circ\theta,
 \qquad \|\Pi_2f_\zeta\|_2^2=\frac{n+2}{2n}P^2a_\zeta.
\]
This derives R097 directly, including its coefficient and cancellation of bT.

Because the radial functions are even under the antipodal map, their nonconstant spherical harmonics begin at degree two. The eigenvalues at degrees two and four are 2n and 4(n+2), respectively. Hence
\[
 \operatorname{Var}_\sigma\phi\le
 \frac{E_\sigma|\nabla_\sigma\phi|^2}{4(n+2)}
 +\frac{n+4}{2(n+2)}\|\Pi_2\phi\|_2^2.
\]
If EσW=ω, completing a square gives
\[
 E_\sigma[2\phi(W-\omega)-(W-\omega)^2]\le\operatorname{Var}_\sigma\phi.
\]
There is no positivity assumption on the signed expression on the left.

Young's inequality for \(\Pi_2\phi=\alpha\Pi_2f_\zeta+\Pi_2Z\), with λ>1, has the coefficients λ and λ/(λ−1) used in both V067 and V069. Converting back to boundary expectation leaves the tensor coefficient
\(\theta\lambda\alpha^2 P(n+4)/(4n)\).
Replacing P by its upper bound produces exactly Λ; it is spent once against E B(u). The appearance of P² in the angular projection and only P in Λ is correct: radial projection contributes the intervening factor 1/P.

Also \(|\nabla_\sigma\phi|^2=(r\phi')^2G/u^2\). Thus J₃≥G/u yields the advertised negative gradient term. For the residual square, \(u(v_0+v_1/u)^2\) is bounded above by
\(uv_0^2+2v_0v_1+v_1^2(u+J_3)/t\); the replacement multiplies v₁²≥0. These facts establish V067's integrated inequality.

## 4. V069's scalar/vector angular gauge and endpoint use

Let X=x−uν and take the spherical vector field B=uψ(r)∇σr. The radial differential maps it to r³ψX/u, while angular area is proportional to ur⁻ⁿ times Euclidean surface area. Consequently
\[
 \operatorname{div}_\sigma B
 =\frac{r^n}{u}\operatorname{div}_\Sigma(r^{3-n}\psi X)
 =r\psi(du-tH)+\frac Gu(2r\psi+t\psi').
\]
This is an ordinary spherical divergence, not a Gaussian divergence. The conversion cancels the weight correctly and introduces no untracked curvature-direction term.

For any unit degree-two harmonic Y,
\[
 E_\sigma ZY=E_\sigma[(Z+2n\Psi+\operatorname{div}B)Y
 +(B-\nabla_\sigma\Psi)\cdot\nabla_\sigma Y].
\]
Both corrections cancel by integration by parts. Weighted Cauchy, using Eσ|∇Y|²=2n, gives precisely the R101a/V069 bound. The vector norm is
\(|B-\nabla\Psi|^2=tG(u\psi-\Psi')^2/u^2\).

Writing the scalar gauge as a+tc/u, multiplication by u produces
\(ua^2+2tac+t^2c^2/u\), so J₃≥G/u gives the first part of V069's R. The vector part uses the same replacement only on the nonnegative coefficient (Ψ′)². This proves the stated majorant and hence E[D_*/L]≤0.

The mass identity is also exact:
\[
 E[(L-up_\omega+(b-\delta_p)u(W-\omega))/L]=1-p_\omega/P\le0.
\]
The centered term needs no sign assumption on b−δ_p. With θ=1.5, the ω² terms cancel between −up_ω and the signed variance expression, so the full expression is affine in ω.

The gauge part is concave in b. The remaining quadratic b-coefficient is u(k+Lℓv). For the endpoint reserve used by the scripts, this coefficient must be nonnegative. The V069 field routine explicitly checks k≥0, and the replay separately checks v≥0. Under these premises, subtracting u(k+Lℓv)(b₁−b₀)²/4 from the corner tests is valid. Without that sign condition one would use its positive part instead.

Finally K=A(X,X)/(GH) lies in [0,1] whenever G>0. The curvature estimate \(q\ge\ell H^2\), with \(\ell=\max\{1/d,(1-2K)/(d-1)\}\), is valid. The resulting expression is piecewise affine in K, with the single internal break 1/(2d). Thus the minimum occurs at 0, 1/(2d) or 1. At G=0 the K-dependent terms vanish, so this limiting case is covered as well.

## 5. Signed support identities: R094/R104

Let s=x·e and z=ν·e. Define
\[
 \Phi(s)=e^{s^2/2}\int_0^s e^{-t^2/2}\,dt=sM(s),
 \qquad M(s)=\sum_{i\ge0}s^{2i}/(2i+1)!!.
\]
Since Φ′−sΦ=1, the ambient weighted divergence theorem gives
\(m=P E[\Phi(s)z]\). With p=P/m, this is E[1−psM(s)z]=0.

Surface integration by parts, using Dγs=−s+bz and |∇s|²=1−z², gives
\[
 E[sa-a'+a'z^2-ba z]=0.
\]
Self-adjointness and Dγz=−qz give
\[
 E[z\{h''(1-z^2)-h'(s-bz)+qh\}]=0.
\]
Adding these three formulas proves the exact identity used in both sources. It needs compactness and stationarity, but no stability inequality.

Central symmetry permits s≥0 when checking the pointwise expression. On z≥0, h≥0 allows replacement by a lower q-bound; the term −psMz requires the upper bounds for p and M. On z≤0 the inequalities reverse: use the upper q-bound and the lower bounds for p and M. This matches both scripts.

For the adverse sector sz≤0,
\[
 u=sz+x_\perp\cdot\nu_\perp\le L\sqrt{1-z^2},\quad
 0\le H=u-b\le(L-b)\sqrt{1-z^2}.
\]
Convexity implies q≤H², so the claimed adverse-sector upper bounds follow. In R094, (18.4−.44)²<324; its positive-sector lower q-bound is supplied by (1.96−.50)²/15>.14. In R104, q≤29²(1−z²) is a safe weakening, and the positive sector uses only q≥0. None of these is a global pointwise curvature bound.

The tail bounds for M follow from the positive series and the ratio bound s²/23 after the first omitted term s²⁰/21!!. For R104, s≤2.73 gives that ratio below 3/8, so the factor 1.6 is valid. The two triangular coordinate substitutions cover the entire square of (s/R,|z|). Their divided positivity implies a lower bound proportional to s²+z²; that pair cannot vanish identically on the boundary of a full-dimensional compact body. Thus positive certificate signs really contradict the integrated identity.

## 6. Independent replacement for the R109/R115 exterior refinement

Here is the full comparison, without relying on the missing R109 text. Put Q=Eq and let r solve r−d/r=b; set Q_*=d/r². Centered dilation and the trace Cauchy inequality imply U≤r and
\(Q\le1-b/U\le Q_*\). Curvature-weighted Jensen gives
\[
 E\sum_i\frac{\kappa_i^2}{1+t\kappa_i}
 \le\frac{Q}{1+tQ/(U-b)}
 \le\frac{Q}{1+tQr/d}.
\]
Since q↦q/(1+tqr/d) has derivative (1+tqr/d)⁻²,
\[
 \frac{Q_*}{1+t/r}-E\sum_i\frac{\kappa_i^2}{1+t\kappa_i}
 \ge\frac{Q_*-Q}{(1+t/r)^2}.
\]
Integrating the logarithmic Jacobian loss and applying Jensen with weight s ds on [0,t] gives
\[
 \int_0^t\frac{s}{(1+s/r)^2}\,ds
 \ge\frac{t^2}{2(1+2t/(3r))^2}.
\]
Exponential Jensen and eˣ≥1+x now yield
\[
 \frac{1-m}{P}\ge L_d(r)+(Q_*-Q)K_d(r),
\]
where
\[
 L_d(r)=\int_0^\infty e^{-rt-t^2/2}(1+t/r)^d\,dt,
 \quad K_d(r)=\int_0^\infty
 e^{-rt-t^2/2}(1+t/r)^d\frac{t^2}{2(1+2t/(3r))^2}\,dt.
\]
Both kernels decrease with r for d≥2. For the second, its logarithmic derivative, apart from the positive factor t, is
\[
 -1-\frac d{r(r+t)}+\frac4{r(3r+2t)}<0,
\]
because d/(r+t)≥4/(3r+2t) for d≥2. Hence an outward rounded radius r_hat≥r is legitimate in both kernels, with no unproved monotonicity shortcut.

The R115 polynomial replacement is justified by the exact identity
\[
 (1+x)^6-(1+2x/3)^2
 (1+14x/3+25x^2/3+184x^3/27+(11/5)x^4)
 =\frac4{405}x^4+\frac{46}{1215}x^5+\frac1{45}x^6.
\]
Thus its polynomial integral is a lower bound for K_d(r_hat). The algebraic identity is valid for all x≥0. It produces a finite polynomial integrand only for d≥6, exactly the n≥7 range of the R115 table; lower dimensions require their own integral evaluation or another polynomial approximation.

If the actual exterior hazard satisfies P/(1−m)≥h₀, it follows that
\[
 (Q_*-Q)K_{\rm poly}(\hat r)
 \le1/h_0-L_d(\hat r).
\]
The right side is nonnegative under the hypotheses. If K_poly>κ>0, then
\[
 3-Q\le3-d/\hat r^2+
 \frac{1/h_0-L_d(\hat r)}\kappa.
\]
This is exactly R115's direction of rounding and its use of the .109 denominator. The hazard bound is indispensable; stationarity or ordinary stability alone does not provide it.

For the polynomial integrals, the only recurrence needed is
\[
 J_0(r)=\int_0^\infty e^{-rt-t^2/2}dt,
 \quad J_1=1-rJ_0,\quad J_{j+1}=jJ_{j-1}-rJ_j.
\]
It follows by integrating the derivative of tʲe⁻ʳᵗ⁻ᵗ²ᐟ². This reconstructs the cited R109 Mills recurrence and the entire analytic R115 transfer. Directed arithmetic is still needed for the table values.

## Scope of the conclusion

These lemmas use ordinary even stability of the actual compact core. They remain valid when imported into the corresponding outer-phase contact arguments with the stated pressure, support and mass-ratio hypotheses. They do not supply those contact reductions, do not turn a generalized tensor bound into a principal-curvature bound, and do not justify a sign certificate whose parameter region extends beyond its hypotheses. I found no unresolved analytic defect in the requested shared foundations. The only missing source was the separately named R109 text; the proof above replaces the needed argument completely.

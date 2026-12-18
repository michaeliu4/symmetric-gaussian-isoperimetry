
## R15. Flow extension and elimination of a resonant boundary mode (candidate for checking)

This uses the half-mass wrong-sign setting S10–S11, Variations V7, and the boundary Poincaré inequality for even h and defective log-Sobolev inequality of V8. Write E for the set, μ for normalized Gaussian surface measure, ⟨·⟩ for its expectation, γ for ambient Gaussian probability, P for Gaussian perimeter. Assume b=H−x·ν=O(1/√n), P=1/√π+O(1/n), T=⟨x⊗ν⟩ symmetric, tr T²→1 and ‖T‖op→0. As in S11 use ⟨xxᵀ⟩=I−S−bT, S=⟨ννᵀ⟩. All gradients below on the surface carry Σ. Assume the integration and cutoff justifications of these notes; in particular assume Brendle's bound from V8 holds by approximation if the regular part has negligible-capacity singularities. The proof needs no rates for curvature. Define
    τ²=tr T⁴,     e=|1−tr T²|+τ²,     g=(x·Tx−tr T)/2,
    d=g−a,      a=median_γ(g),         F={d≤0},
    W=|Tx|²,       v=ν·Tx,       Δ=1_E−1_F,       J={Δ≠0}.
Then
    ⟨d²⟩+⟨|∇_Σ d|²⟩=o(e),       b+(tr T³)/3=o(√e).                  (15.1)
The key point is an ambient spectral gap 4 for the displacement after extending it along the nearly unit flow Tx, whereas its boundary equation prescribes eigenvalue 2.

**Initial estimates.** We have b=O(√e), ‖T‖op=O(e^{1/4}) since τ²≥(tr T²)²/n. Median expansion V7b gives a=−tr T³/3+o(√e), in particular O(√e). For a symmetric matrix D let H_D=x·Dx−tr D. Uniformly for ‖D‖_F≤1,
    ∫Δ H_D dγ=o(√e),          ∫_J |d| dγ=O(e),            γ(J)=O(√e).      (15.2)
Indeed ∫_E H_D=−P T:D by Gaussian divergence. For F diagonalize T; the off-diagonal entries vanish. Put t_i=eigenvalues of T/‖T‖_F, Y=Σt_i(X_i²−1)/√2 and z its median. Gaussian integration by parts gives
    ∫_F (x_i²−1)dγ=−√2 t_i E[X_i² δ(Y−z)].
The weighted density at z is 1/√(2π)+O(τ²+τ|t_i|+t_i²) by the V7b characteristic expansion: insert (1−i√2 t_i ξ)^{-1} into the Fourier integral, whose linear term is odd at z=0, with an integrable O(t_i² ξ²) remainder times the unweighted characteristic function in absolute value. The odd first correction of that function is O(τ |ξ|³) times the Gaussian, and z=O(τ). Thus the residual after adding T/√π has Frobenius norm O(e+√tr T⁶)=o(√e); contraction against T itself is O(e) since Σ|t_i|³=O(τ). This proves the first two assertions because 2∫_J|d|=∫Δ H_T. The last follows from bounded density near the median.

Now ⟨|ν−Tx|²⟩=1−tr T²−tr(T²S)−b tr T³=O(e). Hence ⟨|Tν|²⟩=O(e) using ⟨|T²x|²⟩=O(e), and ⟨W⟩=1+O(e). Even Poincaré gives Var_μ W≤4⟨|T²x|²⟩=O(e), so ⟨(v−1)²⟩=O(e) by |v−1|≤|ν−Tx|. Also
    D_Σ d=−2g−ν·Tν−b v,         D_Σ=Δ_Σ−x^⊤·∇_Σ.
Thus ⟨d⟩=O(√e); Var_μ d≤⟨|∇_Σ d|²⟩≤⟨|Tx−ν|²⟩=O(e). The family d²/e is uniformly integrable by the defective log-Sobolev bound. In fact ⟨d⟩=o(√e): by Gaussian divergence,
    P⟨v d⟩=∫Δ(W−2g d)dγ=o(√e)
using ∫Δ=0, (15.2), ‖W−1‖_{L²(γ)}=O(√e), and Cauchy on ∫_J|g d| with ∫_J |d|=O(e), ∫_J g²|d|=o(1) by bounded Gaussian moments. Also
    ⟨(ν·Tν−tr T³)²⟩=o(e).
Indeed replacing ν by Tx costs O(‖T‖op² e) in squared norm: on W≤2 use normal error, outside use ⟨(1+W)² 1_{W>2}⟩=O(e). The quadratic x·T³x has variance ≤4⟨|T³x|²⟩=o(e) and bias −tr(T³ S)−b tr T⁴=o(√e). Integrating the d equation and multiplying by d−⟨d⟩ now give
    b+tr T³/3=o(√e),          ⟨|∇_Σ d|²⟩=2⟨d²⟩+o(e).                    (15.3)

**Flow.** Pass to a subsequence ⟨d²⟩/e→A. Fix M>2. Use Φ_t x=exp(tT)x, so g′(Φ_t x)=W(Φ_t x) along the flow. The Gaussian Jacobian is
    J_t(y)=exp{−2∫_0^t g(Φ_u y)du}.
Choose a smooth 0≤α=α(d,W)≤1 supported on K={|d|≤1,1/2≤W≤2}, equal to one for |d|≤1/2 and |W−1|≤1/4. On K, for fixed |t|≤3M and n large, J_t≤exp(3|t|−t²/4), since W(Φ_u y)≥W(y)exp(−2|u|‖T‖op). Uniformly there,
    J_t(y)=exp(−t²)+O_M(|d(y)|+|W(y)−1|+e^{1/4}).
Define the even ambient function
    w(x)= e^{−1/2} ∫_{−M}^M (α Δ)(Φ_t x)dt,
where e^{−1/2} here and below means 1/√e, not the exponential constant. Along any trajectory the length of times in K with Δ≠0 is bounded by C times the square root of ∫ 1_K |Δ||d| dt, since d is increasing with derivative ≥1/2 there (the zero orbit has no such times). Thus
    limsup ‖w‖_{L²(γ)}≤C
independently of M by change of variables, the integrable Jacobian bound and (15.2).

For fixed M the ambient constant and degree-two Hermite projections of w tend to zero in L². Indeed for H equal to 1 or H_D, its inner product with w is the integral in t of
    e^{−1/2}∫ α(y)Δ(y) J_{−t}(y) H(Φ_{−t} y)dγ(y).
For H_D replace the last factor by H_D(y)−2t tr(TD): the residual has L⁴(γ) norm O_M(‖T‖op) by the quadratic Gaussian moment bound, Frobenius expansion and |tr D T²|≤τ, so integrating on J costs o(√e) before scaling. Replace the Jacobian by exp(−t²); the error from |d| uses Cauchy as after (15.2), from |W−1| uses its ambient L² bound and ‖1_J H‖₂=o(1), and from e^{1/4} uses Hölder with L⁴. Removing α now costs o(√e) before scaling because γ(J∩{α≠1})=O(e). Use (15.2) and ∫Δ=0. These estimates are uniform over D of Frobenius norm one, hence apply to the whole degree-two projection.

**Derivative estimate.** In Gaussian BV write the derivative of w as an L²(γ) vector plus a remainder measure, with
    limsup ‖vector‖₂² ≤ 2A,      limsup ‖remainder‖_{TV}≤C exp(−M²).      (15.4)
Here is a detailed justification. Use the ordinary distributional derivative, weighing its total variation by the ambient Gaussian density. In the derivative of αΔ, project onto the direction Ty using W(y)>0 on K. The parallel part is Ty/W times the derivative in flow time. Against the pullback Φ_t, integrate this part by parts in t. The endpoint terms have total L¹ norm in the limit ≤C exp(−M²) by (15.2) and the Jacobian expansion (as in the projection argument). Differentiating exp(tT)Ty/W along y=Φ_t x costs O_M(‖T‖op) on K, hence contributes o(1) by γ(J)=O(√e). The transverse derivative of α times Δ costs o(1), since the d derivative is parallel and |∇W|≤C‖T‖op there. The boundary of F has no transverse derivative. The remaining transverse term is the pushforward under (y,t)↦Φ_{−t}y of
    −(P/√e) α(y) J_{−t}(y) exp(tT) [ν−v Ty/W] dμ(y)dt,
with |t|≤M, y∈Σ. These formulas follow from the Gaussian change of variables applied to distributional derivatives; the parallel integration by parts equivalently uses ∂_t(f∘Φ_t)=(Ty·∇f)∘Φ_t in distributions for f=αΔ. Compactly supported test fields and bounded time suffice.

Call a crossing typical if |d|+|v−1|+|W−1|≤e^{1/8}; the atypical part on K costs o(1) in total variation, by Cauchy, (15.3), and |ν−v Ty/W|²=|∇_Σ d|²/W. Discard also typical crossings y for which the orbit has any other boundary crossing within time 2M of y. Their μ-measure is O_M(e). Indeed along almost every flow line in compact flow boxes, transverse crossings alternate in orientation by the one-dimensional BV slicing theorem (tangencies and singularities project to null sets by the area formula). For an ambient point x having a discarded typical crossing within [−M,M], there is a negative crossing within [−3M,3M]. The number of such positive crossings in [−M,M] is at most twice the number of these negative crossings. All these negative crossings lie in a fixed enlargement of K with |d|≤C_M and 1/4≤W≤4. Integrate the counts in γ(x): the area formula supplies density P |v(y)| J_{−t}(y)dμ(y)dt on crossings. The negative count is O_M(e), since ⟨|v|1_{v<0}⟩=O(e); on the typical part the density is bounded below for fixed M. This proves the discard estimate and makes its vector cost negligible. If working only with smooth regular representatives, the assertion about alternating crossings follows directly by transversality on compact orbit segments avoiding the singular set.

On the remaining part the pushforward is one-to-one; at x=Φ_{−t}y its density is the displayed vector divided by P |v| J_{−t}, omitting dμ dt. The squared L² norm thus is at most
    (1+o_M(1)) P ∫_{−M}^M exp(−t²)dt ·⟨|∇_Σ d|²⟩/e .
Here o_M(1)→0 in n for fixed M. This proves (15.4).

**No loss of the displacement.** Put w_L=max(−L,min(L,w)), L>2. For a remaining typical crossing y with |d(y)|≤(L/2)√e, the orbit crosses ∂F at time −d(y)(1+o(1)). For |t|≤M−1 the ambient point x=Φ_{−t}y therefore satisfies w_L(x)=d(y)(1+o(1))/√e: along the integration window there is only this one crossing of ∂E, with positive orientation, and Δ is supported between the two crossings, where α=1. Thus by the same one-to-one change of variables and uniform integrability of d²/e,
    liminf ‖w_L‖₂² ≥ π^{-1/2} ∫_{−M+1}^{M−1}exp(−t²)dt ·(A−ρ(L)),        (15.5)
where ρ(L)→0 as L→∞. By the BV chain rule the derivative bound (15.4) persists for w_L, since a scalar truncation multiplies the derivative measure by a measurable scalar of modulus at most one. The constant and quadratic projections of w_L have limsup norms ≤C L^{-1/2} by the L² bound on w and the uniform Gaussian L⁴ bound on H_D.

**Ambient spectral gap.** Let ℒ be ambient Ornstein–Uhlenbeck generator, z=w_L−∫ w_L. Then ∇(−ℒ)^{-1}z is bounded in sup norm by C L: integrate the Mehler derivative estimate C L exp(−t)/√(1−exp(−2t)). Its L² norm has limsup bounded by half the limsup of ‖z‖₂ plus C L^{-1/2}, because z is even and all degrees after 2 have eigenvalue at least 4. Gaussian integration by parts against w_L gives, on any subsequence where ‖w_L‖₂→B,
    B²≤√(2A) B/2 + C(1+√A)L^{-1/2}+C L exp(−M²).
For rigorous integration, first use the resolvent on Mehler-smoothed z, which has the same bounds. Apply compact cutoffs and send them to one, then remove the smoothing in the L² pairing. Combining with (15.5), first send M→∞ then L→∞. Any accumulating B satisfies B²≥A and B²≤√(2A)B/2. Thus A=0, proving (15.1).

Scope: no exact finite-dimensional comparison is asserted. The estimate is at the normal-defect scale e, not the perimeter scale until an additional argument controls e.

## R16. Closing the asymptotic half-mass reduction, subject to stated inputs

R15 notation: the field Ty/W when integrating by parts is always smoothly extended off K, for example by replacing 1/W with a smooth bounded function equal to 1/W for W≥1/2. The derivative and endpoint identities only use this function on K. The notation e^{-1/2} denotes the reciprocal square root of the variable e throughout.

With the hypotheses of R15 and P≤j_n(1/2), tr T=U>0, b>0, the sequence n→∞ is impossible, using Variations V7b, V8, V13–14. Here V14's error scale e' differs from R15's e only by b²=O(τ²), and its displacement d' is √2 d. In fact
    L=2∫_J |d|dγ=o(e)
by (V8.3) at that scale since ⟨d²⟩=o(e). Write σ=√tr T². The contraction in (15.2) before replacing T/σ by T gives
    L=σ/√π−Pσ²+O(τ²)=σ(1−σ)/√π+O(τ²).
Since σ→1, this implies |1−σ²|=O(τ²), hence e=O(τ²). By V14,
    P≥Pγ(F)−o(τ²).
The median expansion V7b for weights w_i=t_i equal to the eigenvalues of T/σ therefore yields
    1/(18n) ≥ (∑ w_i⁴)/18 + (7/36)[∑w_i⁴−(∑w_i³)²] +o(τ²),
using the rank n ball on the other side. Cauchy–Schwarz gives ∑w_i⁴≥1/n and the bracket is nonnegative. Consequently ∑w_i⁴~1/n and |∑ w_i³|~1/√n. By (15.3), b>0 forces ∑ w_i³~−1/√n. Set J_n={i:w_i>0}. Then
    ∑(|w_i|−1/√n)² ≤n ∑(w_i²−1/n)²=o(1),
    ∑_{J_n} w_i³=o(1/√n)
by ∑|w_i|³≤√∑ w_i⁴. Hölder gives ∑_{J_n} w_i²=o(1). Thus ∑(w_i+1/√n)²=o(1), implying U=tr T~−√n contrary to U>0.

This is a non-effective large-dimension contradiction, not an all-n assertion. Assumptions include the half-mass reduction, the qualitative single-mode estimates tr T²→1, ‖T‖op→0, and the analytic/cutoff and external inputs of R15 and the indicated notes. No fixed-dimension compactness or effective threshold follows merely from excluding such sequences.

## R17. Short qualitative single-mode proof for the selected half-mass minimizers

Goal: obtain tr T²→1 and ‖T‖op→0 as needed in R15, avoiding the quantitative rates of S11, T12 and R13 and without any pinching assumption. Use the same half-mass assumptions as S10–S11, in particular P≤j_n(1/2), U=⟨h⟩>0, b>0, b=O(1/√n), h=x·ν, and the usual even stability and regular-locus cutoffs (ordinary and q-weighted capacity) in dimensions tending to infinity. Set c=1/√π. By Chen and the ball expansion c≤P≤c[1+1/(18n)+o(1/n)]. We use the strict gap in each fixed dimension from Chen §7.

**Dilation cannot disappear.** Set r=h/U, η=b/U. For even g write Q(g)=⟨|∇g|²−(1+q)g²⟩ and Qc(g)=Q(g−⟨g⟩r)≥0. Since Lr=2r+η,
    Qc(g)+2⟨(g−⟨g⟩r)²⟩=Q(g)+2⟨g²⟩+η⟨g⟩².                            (17.1)
Taking g=1 shows ⟨q⟩≤1+η and 2⟨h²⟩≤3U²+bU. Suppose along a subsequence U→0. Use R7's angular bound to contradict this as follows. Write z for radius, ρ for its χ_n density, w=√n/z, u(z) for the angular fraction, f=u−1/2, V=∫ f²ρ. Let π be the radial projection of Pμ. By angular slicing and R7, for any fixed small ε>0 and all large n,
    π ≥ Aρ dz,    A=c w [1−(1/2+ε)/n−C f²]_+ ,
with C absolute (or depending on ε). Indeed use the joint expansion near half and increase C until the bound is trivial elsewhere. Since ∫ wρ=1+3/(4n)+O(n^{-2}) and Var_ρ w=O(1/n),
    ∫ Aρ≥ c[1+(1/4−ε)/n]−O(V+√(V/n)+n^{-2}).
In particular the positive excess π−Aρ dz has mass O(V+1/n).

Let F(z)=−ρ(z)^{-1}∫_0^z fρ. Then ∫ F²ρ≤V by duality from radial Gaussian Poincaré (test against derivatives of smooth bounded functions and integrate by parts); ‖wF‖∞≤C. For the latter, from either tail and |f|≤1 the reciprocal log-density derivative bounds |F| off a unit neighborhood of the mode, where (log ρ)″≤−1; in that neighborhood Stirling bounds ρ below. On z≤√n/2 the left-tail version specifically gives |F|≤C z/n. Consequently
    ∫(wF)²dπ ≤ C(V+1/n),
since w is bounded for z≥√n/2 and ∫_{z≤√n/2}wρ is exponentially small. The radial flux identity ρ Du=−(|x|)_#[(h/|x|)Pμ] and integration by parts now give
    V=∫ρ F dDu ≤ P^{1/2}⟨h²⟩^{1/2} (∫(wF)²dπ)^{1/2}/√n .
Here ρF vanishes at both ends. As ⟨h²⟩→0 this forces V=o(1/n). But then P≥∫Aρ contradicts the ball upper bound, taking ε<1/4−1/18. Therefore liminf U>0, so η=o(1).

**Curvature and angular energy.** Put s=|A| for the norm of the second fundamental form (independent of the radial notation), q=s², m=⟨s⟩, K=|∇A|²−|∇s|², S=A/s and θ=tr S³, setting S=0 at s=0. By V9,
    ⟨s³⟩=O(1),   ⟨K⟩+⟨(s−mr)²⟩=o(1),    ⟨s³⟩−m=o(1).                  (17.2)
For clarity, (17.1) with g=s and D A=(1−q)A+bA² bounds Qc(s)+2⟨(s−mr)²⟩+⟨K⟩ by η m²+b⟨s³⟩. Polarize (17.1) with 1 to see that |m−⟨s³⟩|≤ηm+C√(ηm²+b⟨s³⟩). This first bounds the cubic, then proves (17.2). Test g=χs first with even 0≤χ≤1 capacity cutoffs; replace m by ⟨g⟩, cubic by ⟨χs³⟩, add ⟨q|∇χ|²⟩ to the right under the square root, and use χ²≤χ. Thus Fatou supplies integrability before passing to limits.

No uniformly bounded dimensional projections Π can have ⟨|(I−Π)ν|²⟩→0: as in R14 rotate to fixed coordinates; Gaussian Cheeger on the fibers forces the conditional averages of 1_E to approach indicators in L¹ distance, and BV compactness would give a symmetric indicator at mass 1/2 in that fixed dimension with perimeter ≤c. In particular m stays bounded below, since m→0 gives ⟨q⟩→0 by (17.2), so summing even Poincaré on ννᵀ gives 1−‖⟨ννᵀ⟩‖_F²≤2⟨q⟩→0, forcing rank-one concentration.

**Short weighted commutator.** The V10 estimate
    ⟨q²(tr S⁴−θ²)⟩≤C⟨K⟩
has the following proof. In a principal frame with |κ₁| largest, write C=∇A fully symmetric, p=q−κ₁². Then p|C|²≤(3/2)qK by pairing C with the symmetrization of v⊗A as in R11. All components of C except 111 have total squared norm O(K): off-diagonal last indices are directly bounded by K=|C−∇s⊗S|² and symmetry handles all mixed terms, while for i>1 one has |S_{ii}|²≤1/2 and
    C_{iii}=S_{ii}∑_j S_{jj} C_{ijj}+(C−∇s⊗S)_{iii},
so absorption and Cauchy prove the diagonal claim.

Contract ∇ᵢ∇ⱼ A_{kl} with
    B_{ijkl}=A_{ik}(S²)_{jl}−∑_m A_{im}S_{ml}S_{jk}.
This tensor is antisymmetric in i,j, so the Gauss equation evaluates the contraction up to sign as q²(tr S⁴−θ²). Since div_μ A=0, the weighted divergence in i only differentiates products of two S entries; hence |div_μ B|≤4s|∇S|=4√K. More precisely in the principal frame (div_μ B)_{111}=−S_{11}∑_{i>1} κ_i∇ᵢ S_{i1} since the i=1 products cancel at first order. Its absolute value is at most √p√K/s. The preceding bounds give |(div_μ B):C|≤C_* K. Integrate once by parts to conclude. At s=0 the degree-one homogeneous B is locally Lipschitz and its derivative vanishes a.e. on that set. The capacity cutoff cost is bounded by a constant times ⟨q|∇χ|²⟩^{1/2}⟨K⟩^{1/2} since |B|≤2s and B_{i111}=0 in the chosen frame.

**Qualitative alignment.** For bounded even ambient scalar or matrix W with ⟨q|∇W|²⟩=o(1), the scalar ground transform and (17.1) give
    Qc(sW)+2⟨|sW−⟨sW⟩r|²⟩ ≤ ⟨q|∇W|²⟩+O(b⟨s³⟩+η)=o(1),
summing over components and using the same cutoffs for regularity as in (17.2). Hence ⟨q|W−⟨sW⟩/m|²⟩=o(1) by (17.2). Take W=S+θννᵀ as an ambient tensor. Its intrinsic derivative terms times q cost O(K), and its two off-diagonal normal slots cost 2q²(tr S⁴−θ²), since differentiating Sν=0 yields −SA. Therefore W aligns with C₀=⟨sW⟩/m. Also θ aligns with θ₀ defined by θ₀+θ₀³=tr C₀³, since tr W³=θ+θ³ and trace of the cube is uniformly Lipschitz on bounded Frobenius balls. Pointwise W²−θW=S²−θS, whose squared norm is tr S⁴−θ². By the commutator and splitting at small s, ⟨q‖W²−θW‖_F²⟩→0; thus ‖C₀²−θ₀C₀‖_F→0.

If |θ₀|≥c₀>0 on a subsequence then the spectral projection Π of C₀ on |eigenvalue|≥c₀/2 has bounded rank. From Wν=θν and alignment we get ⟨q|(I−Π)ν|²⟩→0; also ‖(I−Π)C₀‖_F→0 so ⟨‖(I−Π)A‖_F²⟩→0. Even Poincaré on |(I−Π)ν| shows it concentrates about its mean. Uniform integrability of q and ⟨q⟩≥m² then force this mean to tend to zero, contradicting fixed-coordinate nonconcentration. Hence θ₀→0, ‖C₀‖op→0.

Finally choose a smooth cutoff ψ of θ equal to 1 on |θ|≤1/3, zero on |θ|≥2/3. Then g=sψ has ⟨(s−g)²⟩→0 by weighted alignment and ⟨|∇g|²⟩=o(1) by the Kato estimate (on its support p≥c₁q, since otherwise |θ| approaches 1). Thus Var s→0 by Poincaré. Moreover Qc(g)→0 by the preceding ground transform, so polarization with 1 in (17.1) yields ⟨qg⟩−⟨g⟩→0. Mean-zero stability also gives ⟨q(g−⟨g⟩)²⟩→0, showing ⟨qg⟩=⟨q⟩⟨g⟩+o(1). Since m stays positive, ⟨q⟩→1 and m→1. As θ→0 in q-weighted L², we conclude ⟨‖A−C₀‖_F²⟩→0. Integration by parts gives ⟨A⟩=T+b⟨ννᵀ⟩, so tr T²→1 and ‖T‖op→0. No quantitative curvature rate or pointwise assumption intervenes.

## R18. Exact half-volume projective isoperimetry in even ambient dimension

For a≥1/2 and b≥a+1/2 put s=a+b. The beta median t satisfies
    (a−1/3)/(s−2/3)< t ≤ (a−1/4)/(s−1/2).                    (18.1)
The upper bound includes equality at (1/2,1). A direct proof follows; no historical priority claimed. As a consequence, for antipodal sets on S^{2n−1}(√(2n)) with probability perimeter, the half-volume optimum is attained by the balanced split (n,n) in Viana's formula. In fact for every admissible unbalanced pair k+l=2n, a=k/2<b=l/2, the half-volume candidate satisfies
    log[J_{2n,k}(1/2)/J_{2n,n}(1/2)] > (b−a)²/(96 s a b).         (18.2)

**Beta comparison via log-gamma deviance.** Fix c∈{1/4,1/3}. If X,Y are independent unit-rate Gamma variables of shapes a,b then t≤(a−c)/(s−2c) iff
    Pr[X/(a−c)<Y/(b−c)]≥1/2.
Set r=a−c>0 and d=b−a>0. The density of x=log(X/(a−c)) is proportional to exp[−r U(x)+cx], where U(x)=exp(x)−1−x; the analogous log of Y replaces r by r+d. For u>0 let x_−<0<x_+ be the inverse values of U and put
    w_±(u)=exp(c x_±)/|exp(x_±)−1|,     W=w_−+w_+,     D=w_−−w_+.
Pair the two deviances u>v and swap their assignment to X and Y. Whichever variable has the larger deviance lies to the left of the other iff it is on the negative branch. Thus the sign of twice the displayed probability minus one is the sign of
    ∫₀^∞ D(u) e^{−r u} K_{r,d}(u) du,
    K_{r,d}(u)=∫₀^u W(v)e^{−r v}[e^{−d v}−e^{−d u}]dv.
These integrals are finite by the original probability formula.

To determine the sign of D, write z=(x_+−x_−)/2. Then exp(x_±)=z(coth z±1), by U(x_+)=U(x_−), and z increases from 0 to ∞. Elementary cancellation gives
    D>0  iff  2z cosh((1−c)z)>sinh((1+c)z)+sinh((1−c)z).
For c=1/3, substituting z=3y gives 6y cosh(2y)−sinh(4y)−sinh(2y)<0: coefficients at y and y³ vanish and all higher odd coefficients are negative, since 6(2k+1)<4·4^k+2 for k≥2. This proves the strict lower bound. For c=1/4, write z=4y. The coefficient at y^{2k+1} times (2k+1)! in 8y cosh(3y)−sinh(5y)−sinh(3y) is
    3^{2k}[8(2k+1)−3−5(5/3)^{2k}].
It vanishes at k=0, is positive at k=1, and is negative for every k≥2 by geometric growth. Dividing the series by y³ gives a strictly decreasing function from a positive value to negative infinity. Thus D changes sign once from positive to negative.

For c=1/4 compare to the pair (a,b)=(1/2,1), i.e. r₀=1/4, d₀=1/2. Its median equals 1/4=(a−c)/(s−2c), so the sign integral vanishes. For any r≥r₀,d≥d₀ its kernel ratio
    e^{−(r−r₀)u} K_{r,d}(u)/K_{r₀,d₀}(u)
is nonincreasing in u: indeed K'_{r,d}(u)=d e^{−d u}∫₀^u W(v)e^{−r v}dv, and the corresponding derivative ratio is nonincreasing, as the ratio of the two integrals is a running weighted mean of e^{−(r−r₀)v}. Integrate from zero to obtain the K ratio as another running weighted mean. Multiplying the zero sign integral by this decreasing ratio favors the positive part and proves the upper bound in (18.1).

**Projective consequence.** In Chen (2.1) the rank-dependent factor is exp(ℓ(t))/B(a,b), where ℓ(t)=(a−1/2)log t+(b−1/2)log(1−t). Put p_z=(a−z)/(s−2z). Then
    dℓ(p_z)/dz=(1/2−z)(b−a)²/[(s−2z)(a−z)(b−z)].
By (18.1) and integration through z=1/4,
    ℓ(t)−ℓ(p₀) ≥ (3/32)(b−a)²/(s a b).
At the mean p₀ the log rank factor relative to the equal split is −R(a)−R(b)+2R(s/2), with R(x)=log Γ(x)−(x−1/2)log x+x−log(2π)/2. The function 1/(12x)−R(x) is strictly convex: its second derivative 1/(6x³)+1/x+1/(2x²)−ψ′(x) is positive by integrating u/(1−exp(−u))<1+u/2+u²/12 against exp(−xu), using the geometric series for the trigamma integral. The elementary inequality follows from coth v<1/v+v/3 by multiplying by v sinh v and comparing the series. Consequently the log difference at p₀ exceeds −(b−a)²/(12 s a b). This proves (18.2) since 3/32−1/12=1/96. For integer ranks in even ambient dimension any unequal pair meets the shape separation in (18.1). Viana's classification gives the stated exact optimum.

The lower Kerman-type inequality has external precedent (see Lyon, https://arxiv.org/abs/2610.39202, Theorem 5); the proof here is included so the comparison needs only the stated general principles.

## R19. Half-volume projective comparison in every ambient dimension

R18 extends to odd ambient N≥5: among integer splits k+l=N the two nearest-balanced splits strictly outperform every other split at half volume. Thus Viana's classification gives their exact value. (For N=3 there is no rival split.) In fact, for the continuous beta expression with real ranks ≥1 and fixed sum, the unique minimum is the balanced pair.

**Odd N.** Write a=(N−1)/4≥1, b=a+1/2, s=a+b for the nearest pair of beta parameters; let A+B=s, B−A≥3/2 denote a rival. Compare both with the formal balanced beta expression at parameters s/2. From R18 the log excess for the rival exceeds
    (B−A)²/(s A B) · [1+2/s+1/A+1/B]/96.
Indeed in the ℓ integral use the lower bound 1+(2/s+1/A+1/B)z for the ratio of its inverse denominator to that at zero, and ∫₀^{1/4}z(1/2−z)dz=1/96. Dividing by (b−a)²/(s a b), the rival excess is therefore greater than
    (3/32)(1+12/(5a))
by AB<ab, 1/A+1/B≥4/s and s≤5a/2. For the nearest split the divided log excess is at most
    (1/9)(1−1/(3a))^{-3}−1/15.
Here integrate ℓ up to z=1/3 using each denominator factor's individual minimum, and note R″(x)≥1/(6x³)−1/(30x⁵)≥(4/5)/(6x³) on x≥1. The first inequality follows by the trigamma integral and coth v≥1/v+v/3−v³/45 (multiply by v sinh v and compare coefficients). The nearest upper bound is strictly less than the rival lower bound: as functions of 1/a in [0,1] the first is convex, the second linear, and both endpoints suffice.

**Real ranks.** For all a≥1/2, b>a the beta median t satisfies
    t ≤ (a−c_*)/(a+b−2c_*),     c_*=1/2−1/(4G),
where G=∑_{j≥0}(−1)^j/(2j+1)² is Catalan's constant. This is the largest constant in (0,1/2) valid on the whole range. Indeed repeat the upper-bound sign argument of R18 for c=c_*, comparing to r₀=1/2−c and d₀↓0 after division of the kernel by d₀. The limiting integral is finite by exponential decay (dominate the kernel factor divided by d by u−v). For any c∈(0,1/3), D has a single crossing from positive to negative: after dividing the coefficient of z^{2k+1} in the sign test by (1−c)^{2k}/(2k+1)!, its sign is the sign of
    2(2k+1)−(1−c)−(1+c)[(1+c)/(1−c)]^{2k}.
The sequence vanishes at 0, is positive at 1, then eventually negative with one sign change by strict concavity. Dividing the series by the last positive power gives a strictly decreasing function.

The limiting comparison integral is zero for c=c_* because the derivative at d=0 of the beta CDF of parameters (1/2,1/2+d) evaluated at (1/2−c)/(1+d−2c) is
    2G/π − (2/π)/(4(1/2−c)).
Use x=sin² y in the CDF; its shape derivative at x=1/2 is (4/π)∫₀^{π/4}log(2 cos y)dy=2G/π by integrating the Abel power series of log(1+exp(2iy)). The density at 1/2 is 2/π. Normalizing factors in the sign integral are positive and smooth there. The derivative also proves sharpness by taking d↓0. Since 2/9<c_*<1/3 (e.g. four terms of the alternating series give G>.9), insertion of c=2/9 in the gain step of R18 gives
    log[J_{N,k}(1/2)/J_{N,N/2}(1/2)] > (7/81−1/12)(b−a)²/(s a b)
for any real split with parameters a=k/2<b=(N−k)/2, a≥1/2. This last formula concerns the continuous beta expression, not realizability in fractional dimension.

## R20. Two-lift angular tail and median constants (for Variations V16–17)

Here n≥4, d=n−1, 0≤λ≤.5/√n. Assume the unchanged V16–17 lift and notation: μ normalized stationary surface measure, t=|X|², u=X·ν, p=u²/t, z=2sin²φ−1 for the monotone beta quantile, x=t/n, y=t/d−1,
    B²=x(1−(2√2/3)z)/(1−z²),      H=1−1/(3n),
    L=H√[2(exp y−1−y)/y²],      f=(L−H)/(t−d).
Set G=(B²−L²)/(2L)+2t f′. Then
    ⟨(1−p) 1_{t≥4d} G_+⟩ < .004/n,                                   (20.1)
    A=J_{2n,n}(1/2)/j_n(1/2) ≥ 1−(11/36)/n−.024/n².                    (20.2)
This does not address the interior, the radial comparison P≤L² or the λ term of V16.

**Flux bound.** Let π be the law of t, and write the pushed measure 2t(1−p)dμ as F(t)dt. Indeed its distributional derivative is the pushforward of (d−t−λu)dμ by (V16.1), hence it has a locally BV density. Extend by zero to negative t. On t≥d+1 one has t−d>λ√t and
    (d−t−λu)/(1−p) ≤ −[(t−d)+√((t−d)²−λ²t)]/2
by optimizing over |u|<√t (the cross-multiplied inequality holds also at the endpoints). Consequently F′≤[(d−t)/(2t)+λ²/(2(t−d))]F in distributions. Equivalently F/M has a nonincreasing representative for M(t)=t^{d/2} exp(−t/2)(t−d)^{λ²/2}. At t₀=d+1, F(t₀+)≤(d+.03)π([0,t₀]) since d−t−λu≤d+λ²/4. For t≥4d, lower-bound F(s) by F(t)M(s)/M(t) on [t₀,t₀+2]. Since π≥F(s)ds/(2s), adding the two mass requirements gives
    F(t)≤[M(t)/M(t₀)] (d+.03)/[1+.63(d+.03)/(d+1)] .
Here ∫_{t₀}^{t₀+2}M(s)/(2s M(t₀))ds≥(1−exp(−1))/t₀ by d≥3.

Write w=y−3≥0. The pushed measure (1−p)dμ in the w variable has density dF(t)/(2t), where d is the number n−1. The preceding estimate gives
    d F(t)/(2t) ≤ .1 d exp(−.806 d) exp[−(3d/8+1/4−.011)w].              (20.3)
To verify the initial coefficient at w=0, it is bounded by
    (d+.03)/[8(1+.63(d+.03)/(d+1))] · [4d/(d+1)]^{d/2}
       · exp[−(3d−1)/2] (3d)^{1/(8(d+1))}.
Use (3d)^{1/(8(d+1))}≤1.072, d log(1+1/d)≥3 log(4/3), and (3−log 4)/2>.806. The slope bound follows from (1+w/4)^{d/2−1}≤exp[(d/2−1)w/4] and (1+w/3)^{λ²/2}≤exp(.011w).

**Angular quantile.** Set a=n/2 and K(a)=Γ(a+1/2)exp(a)/(2√π a^a); .69<K(a)≤1/√2. Indeed log K has derivative ψ(a+1/2)−log a>0 using ψ′(a+1/2)<1/a by midpoint comparison of the reciprocal-square sum to its integral, and the limit and initial value follow by Stirling and a=2. For x≥4(1−1/n), the matching upper tail probabilities are
    Q=∫_{ax}^∞ v^{a−1}e^{−v}dv/Γ(a)=C_a∫_z^1(1−v²)^{a−1}dv,  C_a=Γ(a+1/2)/(√π Γ(a)).
The first expression lies between (ax)^{a−1}e^{−ax}/Γ(a) and that term times x/(x−1), by monotonicity of v^{a−1} and the tangent to the log density. At z=.8 the second expression is at least C_a(.36)^a/(2a), which divided by the preceding upper estimate is
    K(a)(x−1)[.36 exp(x−1)/x]^a >1.
For n=4 use x≥3, a=2; for n≥5 use x≥3.2, making the bracket >1. Hence z>.8. Using the second expression ≤C_a(1−z²)^a/(2az) and the first lower bound gives
    (1−z²)^{-1}≤ exp(x−1)x^{1/a−1}(K(a)/z)^{1/a} ≤ exp(x−1)x^{1/a−1}.
Splitting B² into the two terms with denominators 1±z therefore gives
    B²≤.54 x+.0572 x^{2/n} exp(x−1).                                 (20.4)

**Scalar tail bound.** The following elementary estimate suffices:
    G ≤ exp(w/2)(c₀+c₂ w²),                                            (20.5)
where (c₀,c₂)=(0,.009) for d=3, (0,.015) for d=4,5, and (.05,.035) for d≥6. Here are details to reproduce the constants with ordinary power series.

Write E=exp(y)−1−y. Differentiation gives
    4t f′/L=(4/d)(1+1/y)[1/2−2/y+y/(2E)+1/√(2E)] ≤ y/(5d).
Indeed 5.65 exp(w/2)≤√(2E)≤5.7 exp(.6w) from 1≤E′/E≤1.2 on y≥3. After clearing denominators the desired inequality follows from
    (y³−10y²+30y+40)E ≥10 y²(y+1)+57 y(y+1) exp(.6w).
In powers of w the first four derivatives of left minus right at zero exceed 33, 90, 159, 302. For order k≥4 the left derivative is exp(3)[67−4k²+k³]−24·1_{k=4} and the right is 57(.6)^k[12+7k/.6+k(k−1)/.36], at most 57·12 since the latter product decreases from k=4 on.

For the remaining inequality write r=1−1/n, so x=r(4+w). Use x^{2/n}≤(4r)^{2/n} exp(w/(2n)). By (20.4),
    B²/H² ≤ C(4+w)+D exp(ρw).
Choose constants as follows, including bounds α≥2/(5d), β≤2·5.65/H:
    d=3:   C=.482, D=.872, ρ=7/8,   α=2/15, β=12.3;
    d=4,5: C=.505, D=.989, ρ=11/12, α=1/10, β=11.96;
    d≥6:   C=.54, D=1.15,  ρ=1,     α=1/15, β=11.3.
These follow by substituting upper n values 4,6,∞ respectively: r/H² and (4r)^{2/n}exp(4r−1)/H² increase with n. For the second claim, on writing h=1/n its log derivative is 2log(4(1−h))−2h/(1−h)−4+2/(3−h)<0.

Multiply (20.5) by 2L y²/H². By the bounds just proved it suffices to show
    y²[C(4+w)+D exp(ρw)] + (α y−2)E ≤ β y(c₀+c₂ w²)exp(w).
All Taylor coefficients about w=0 compare in the required direction. Explicitly the kth derivative of the right is β[c₀(3+k)+c₂ k(k−1)(k+1)]. An upper bound for the left derivative is
    C a_k + D ρ^{min(k−2,4)}[9ρ²+6kρ+k(k−1)]
      +20.086 α(3+k)−40.17 + b_k ,
where (a₀,…,a₃)=(36,33,20,6), (b₀,b₁,b₂)=(8−12α,2−7α,−2α), all later entries zero. Using the three rows of fractions above, the differences at k=0,…,5 are respectively bounded below by
    (.53,.38,1.16,2.01,1.43,.98),  (.26,.07,.96,2.13,2.33,3.68),  (.85,.47,1.55,3.82,6.73,13.58).
For k≥6 the difference is cubic; its value and first three forward differences at 6 are positive, bounded below respectively by (4,2,3,.66), (10,8,6,1), (30,28,14,2). This proves (20.5). The rounded exponentials used here follow directly from the Taylor series through degree 20 with the geometric tail bound, in particular 20.085<exp(3)<20.086.

Combining (20.3) and (20.5), the tail in (20.1) is at most
    .1 d exp(−.806d) [c₀/a_*+2 c₂/a_*³],     a_*=3d/8−.261 .
Multiplying by n=d+1 gives <.0033 for d=3, <.0013 for d=4, and <.0013 for d=6; the bound decreases within each row. This proves (20.1).

**Median.** Put h=1/n≤1/4. The χ_n squared median is ≥n−2/3, beyond the mode. Using the χ density at that lower radius and the balanced beta density gives
    log A ≥ R(n)−R(n/2)−[(1−h)log(1−2h/3)/(2h)+1/3]
with R as in R18. The first difference is at least −h/12 since 1/(12x)−R(x) is convex tending to zero. The bracket has coefficients (2/3)^j(j+3)/(6j(j+1)), j≥1, beginning with 2/9, 5/81, 2/81. The sum from j=3 on is at most (2/81)h³/(1−2h/3). Thus log A≥−(11/36)h−.06914h²=−v. Since v≤.081, exp(−v)≥1−v+(1−.081/3)v²/2 yields (20.2).

## R21. Two supplementary elementary inequalities for V16 and V19

For V19 use y=Z−1, E=exp(y)−1−y, F=2 E/y². Then
    1/√F(y) ≥ √(exp(1)/2)−Z/6,      Z≥0.
Indeed J=1/√F=|y|/√(2E) is smooth by continuation across zero, and for y≠0
    J″=sgn(y)[3y E′²−4E E′−2y E E″]/(2E)^{5/2}.
The bracket divided by exp(y) equals
    2y sinh y−8 cosh y+8+2y²=∑_{k≥3}(4k−8)y^{2k}/(2k)!.
Hence J′ attains its minimum −1/6 at y=0; integrate from −1. Since ψ′(Z)=J/√(2Z) for V19, this gives
    ψ≥√(exp(1) Z)[1−Z/(9√(2 exp(1)))].
In particular ψ²≥2.71828 Z(1−.04767Z)² for 0≤Z≤4.

For the multiplier of V16 with λ>0, U=⟨u⟩>0, the elementary bound
    −λ⟨u f⟩≤ λ²‖f‖₂/4      for every f≥0
follows from (13.1). Indeed set m=⟨u_-⟩, ξ=m/U. By Lu=2u+λ, Q(u_-)=λm−2⟨u_-²⟩. Hence
    (2+4ξ)⟨u_-²⟩ ≤ λm(1+ξ)−2ξ²⟨u²⟩ ≤ λm(1+ξ)−2m²(1+2ξ)²
since ⟨|u|⟩=U+2m. Thus ⟨u_-²⟩≤λm/2−m²≤λ²/16. No hypothesis on the size of U is needed.

## R22. The zero-order angular comparison of Variations V20

For −1≤y≤3, F=2(exp y−1−y)/y²,
    D=F−exp y+(2/3)y exp(y/2)√F ≥0,
strict except at zero. Indeed F is the average of exp(ty) under density 2(1−t) on [0,1], so exp y−F has sign y. It suffices that 4y² exp(y)F−9(exp y−F)² has sign y. Multiply by y⁴ exp(−y) to obtain
    G=(−y⁴+36y²−36)exp y−(8y⁴+36y²−72)(1+y)−36(1+y)²exp(−y).
Now
    G/y⁷=1/3−7y/240+y²/240+∑_{k≥10}a_k y^{k−7}/k!,
where a_k=−k(k−1)(k−2)(k−3) plus 72(k−1) for even k and plus 72k(k−2) for odd k. All these a_k are negative. The expression is decreasing on [0,3], thus bounded below by (207 exp(3)−3600−576 exp(−3))/2187>.24. On [−1,0] it is ≥1/3−∑_{k≥10}1/(k−4)!>.33. This proves the comparison.

## R23. V16–21 lift cross-check

Cold read: radial ODE and endpoint asymptotics of V17 as used in V19 check directly by writing M=(x−r)P−hxP′; differentiating the formula for z/√(1−z²) gives
    2r M′−r M(1/x+P′/P)−2r²−M²/(xP)=0.
At zero use the smooth 1/n-th powers of the two distribution functions. At infinity the upper tails show cos φ asymptotic to a positive multiple of x^{1/2−1/n}e^{−x/2}, giving P of order x^{−2r}e^x. These are precisely the endpoint properties needed with V19. Omitted axes in V16 have tubes of measure O(εⁿ), cutoff cost O(ε^{n−1}). The opposite-angle map keeps ξ as the relevant angular coordinate, with stretch evaluated at the reflected angle; it is not a relabeling of the first-map variable. Lift integrals are finite: a≤L=O(e^{t/(2d)}), b₋²=O((1+t)e^{t/n}) by R20, f,f′ regular and O(e^{t/(2d)}), all with the Gaussian surface tail for n≥4.

V20 checked algebraically: U(v)=(1−c)csc²v+(c/2)csc²(v/2); the two δ polynomial lower bounds, angle discrepancy Bernstein minima, and all interpolation signs and factors including 4t f′ L/h=4H²ZJ/r check. V21’s Taylor signs and coefficient products also pass; R22 supplies (iii). Thus the V16 compact and tail angular contributions together are at most (.013+.0033)/n. With R20.2 this leaves more than .0054/n for the multiplier. This check does not itself prove the multiplier estimate or S10, nor does it address n=3.

## R24. The inherited dimension-free lower bound, with no rank pinching or spherical continuity step

The lower-envelope statement is Sihan Chen, https://hexagonmath.org/pdf/2611.00518v1 Thm. 1.1 (preprint). We give a direct version of the argument for the needed **inequality**, using as geometric input C. Viana, *Isoperimetry and volume preserving stability in real projective spaces*, https://arxiv.org/pdf/1907.09445 Cor. 1.3 and §4.1. This does not rely on the preprint's finite attainment, critical-rank formula or nonattainment discussion. No claim of priority is made.

**Exact projection lift.** Fix a symmetric set E⊂ℝⁿ of finite Gaussian perimeter and mass a∈(0,1). On the sphere S^{N−1}(√N) with normalized area, N>n+2, take E_N to be its preimage by projection onto the first n coordinates. In the chart
    (x,θ)↦(x,√(N−|x|²) θ),   |x|<√N,   θ∈S^{N−n−1}(1),
the metric is block diagonal; the inverse of the first block is I−xxᵀ/N. The volume element is ρ_N(x)dx times uniform probability in θ, where
    ρ_N(x)=Γ(N/2)[πN]^{−n/2}/Γ((N−n)/2) · (1−|x|²/N)_+^{(N−n−2)/2}.
Thus the spherical probability perimeter of E_N is
    ∫_{|x|<√N} ρ_N(x)√(1−(x·ν_E)²/N) d|D1_E|(x).
Indeed E has ordinary BV locally, and the lifted indicator in this chart has just its x-derivative tensored with the angular measure; taking its covector norm in the inverse metric and multiplying by the volume density gives the display. Equivalently use local patches and the divergence definition of BV. The missing axis has codimension N−n: cutting out an ε-tube with gradient O(ε^{−1}) costs O(ε^{N−n−1}), so adds no perimeter. The ratio of ρ_N to the Gaussian density tends pointwise to one and is bounded by C_n exp((n+2)/2), by the gamma ratio and log(1−v)≤−v. Dominated convergence gives simultaneously a_N:=σ_N(E_N)→a and P_{σ_N}(E_N)→P_γ(E). This works for arbitrary Gaussian BV, without having to preserve mass under approximation.

**All ranks, varying masses.** Viana's isoperimetric regions are thresholds of a squared block norm, with complements absorbed by swapping blocks. For k+l=N and T the squared norm of the first k coordinates divided by N, T has density f of Beta(k/2,l/2) and |∇_S T|=2√(T(1−T)/N). Thus at mass a_N one has the lower bound by the minimum over 1≤k≤N−1 of
    J_{N,k}(a_N)=2√(t(1−t)/N) f(t),
where t is the a_N-quantile of T. Pass to a subsequence of minimizing ranks; either k is fixed, l is fixed, or both tend to infinity. In the first case NT converges in law to χ²_k by the ratio of independent chi-squares, and its density converges locally uniformly on (0,∞) by the beta formula and gamma ratio. Its a_N-quantile therefore converges to R_k(a)², giving the limit j_k(a). The second case by swapping gives j_l(1−a).

If both ranks diverge, put p=k/N, s=√(2kl/N³) and z=Φ^{-1}(a). Writing U,V for independent χ² variables of k,l degrees, respectively, gives
    (T−p)/s  ≍  [√(l/N)(U−k)/√(2k) − √(k/N)(V−l)/√(2l)]/[(U+V)/N],
where ≍ means equality in law. The numerator converges in law to a standard normal by the independent CLT and subsequential limits of the two coefficients whose squares sum to one; the denominator tends to one in probability. Thus t=p+(z+o(1))s, valid also when p tends to zero or one. At t=p the displayed perimeter expression equals
    exp[R(N/2)−R(k/2)−R(l/2)]/√π → 1/√π,
where R is the Stirling remainder of R18. The log ratio at t versus p is
    (k−1)/2 · log(t/p) + (l−1)/2 · log((1−t)/(1−p)) → −z²/2.
Indeed the relative deviations are O(k^{−1/2}), O(l^{−1/2}); the terms linear in them with weights k,l cancel exactly, and the total cubic remainder is o(1). The resulting limit e^{−z²/2}/√π equals lim_{k→∞} j_k(a): use R_k(a)²=k+(z+o(1))√(2k) by the same CLT, then apply Stirling and expand the χ density at √k. Hence this limit is also at least the infimum over all finite ranks. No distinction for a=1/2 or continuity bound for varying a_N is needed.

Finally for m>1/2, j_k(1−m)>j_k(m). This is immediate for k=1. For k≥2 a negative minimum of their difference must be interior since it vanishes at both ends of [1/2,1]. At any nonpositive interior minimum,
    j_k″(1−m)−j_k″(m)<0
by j_k″=−[1+(k−1)/R_k²]/j_k and strict increase of R_k. This also rules out interior zero after nonnegativity. Taking the lower limit in the projection bound proves
    P_γ(E) ≥ inf_{k≥1} j_k(max(a,1−a)).
The reverse inequality for the profile **over all dimensions** is by the balls and their complements. The bound incurs no implicit restriction k≤n, which must be handled separately.

### R24b. Cross-check and optional n=3 simplification

V22 of the Variations lane passes independently including the single-angle version, tail comparison, moment interpolation, and constants. An alternative to the covariance estimate there uses R21: the χ²₃ median exceeds 47/20 since the CDF at x=47/20 is
    √(2x/π) [Σ_{i≥0}(−x/2)^i/(i!(2i+1))−exp(−x/2)] <.4971
by taking degrees 10 and 11 respectively. Thus A>.89768 and H+.019/3+.002<.89723. V22's estimate ⟨f²⟩<2.35(H/12)² and R21 give
    −b⟨u f⟩≤b²‖f‖₂/4≤.069√(2.35) H/48<.002.
This avoids the need to bound the mean, variance or convexity of f in this dimension.

## R25. Elementary inverse-branch argument replacing all Berg–Pedersen inputs in R6

The R6 no-skipping argument needs no specialized gamma-median or inverse-branch estimates as external inputs. Here is a self-contained replacement for its baseline ξ paragraph. We write ξ(r) here for what R6 denoted ξ(1+r). This exercise does not alter the literature attribution of that inverse-branch substitution.

At x=k/2=1/(2u²), the law of a Gamma(x,1) variable divided by x and then logged has density
    A/(2u√π) · exp[−x(e^t−1−t)].
For each r>0 let t₋<0<t₊ be the inverse values of e^t−1−t. Taking the difference of the two half-line integrals gives
    b=A u W,    W=(1/2)∫₀^∞ e^{−s} ξ(2zs)ds,
    ξ(r)=1/(1−exp(t₋))−1/(exp(t₊)−1),     z=u².
We claim, with c=8/135,
    ξ(0)=2/3,     0<ξ′(r)≤c,     ξ′(r)≥c(1−r/3).                      (25.1)

Put w=(t₊−t₋)/2>0. Equality of the two deviances gives e^{t_±}=w(coth w±1). Define
    h=w coth w−1,    v=(w²−h²)/h=3−g.
Then r=h+log(sinh w/w) and ξ=2/v. We have 2<v<3: the first inequality is exactly sinh w>w, and the second is
    w²+(w/2)sinh(2w)+1−cosh(2w)>0
by the power series (coefficients positive from degree six on, lower ones zero). In particular 0<g<1. Direct differentiation gives
    dh/dw=h(v−1)/w,     dr/dw=hv/w,      r≥3h/2,
the last bound by dr/dh=v/(v−1)≥3/2. At zero h=w²/3−w⁴/45+O(w⁶), v=3−2w²/15+O(w⁴), r=w²/2+O(w⁴); hence ξ extends smoothly and Y:=dξ/dr starts at c.

With dots denoting derivatives in h,
    h(v−1) ġ = 2h(1−g)−gv,
    Y = 2(v−1) ġ /v³ = 4(1−g)/v³−2g/(hv²),
    (2−g)h Ẏ = (2−g)4(1−g)/v³−(5+4gh/v)Y.                              (25.2)
The last equality follows by differentiating the second. The forcing is positive and at most 8/27=5c, since (1−g)/(3−g)³ is decreasing. Thus 0<Y≤c by scalar comparison. In particular ġ≤c·27/4=2/5 as v³/(v−1) increases with v. Hence g≤2h/5.

For h∈[0,2] a subsolution in (25.2) is c(1−h/2). Indeed it suffices to check
    (2−g)4(1−g)/v³ ≥ c[5−(7−g)h/2+4gh(1−h/2)/v].
The left decreases in g and the right increases. Substitute g=2h/5, then multiply the difference by v³. The resulting polynomial of degree five has coefficients 0,4,−16/5, greater than 1.099, greater than −.160, and positive, respectively, by direct expansion. It is at least h(4−3.2h+.77h²)≥0. All comparisons through h=0 are valid by continuity: any violation has a wrong-direction derivative throughout the open interval of violation, impossible starting at equality or an ordered endpoint. For h≥2 positivity suffices; r≥3h/2 now proves (25.1).

In R6 this gives directly by integration
    i!c ≥ h_i ≥ i!c[1−(2/3)(i+1)z].
For 0<z≤1/4 use h₀≥5c/6, h₁≥2c/3, h₂≥c. The lower bound for (β−1/3)/z becomes c[(5/6)(11/12)+4/3]−1/9>0 and β_z has the stronger lower bound 2c−(13/12)c−(1/3+c/4)/3>−.086, so all subsequent constants stand. To see W_z=h₁ and z(h₁)_z=h₂−2h₁ use dominated convergence for W and change the integration variable to zs in h₁; no estimate on ξ″ is needed.

The median bound used elsewhere also follows readily on the **upper** side: ξ>0 gives b>0. For quantitative median estimates still use the respective cited inequalities, or independent bounds. R25 replaces just the R6 inverse-function requirements.

## R26. Two self-contained consequences for the combined manuscript

**Gamma medians.** In R25 let G,f be the CDF and density of Gamma(x,1). Then W=[G(x)−1/2]/f(x) since f(x)=A u/√π. By (25.1),
    1/3 < W ≤ 1/3 +4/(135x).
For x≥1 and 0≤s<x set
    I(s)=[G(x)−G(x−s)]/f(x)=∫₀ˢ e^v(1−v/x)^{x−1}dv.
At s=x(1−e^{−1/(3x)}), use log(1−v/x)≤−v/x to get I(s)≤x(e^{s/x}−1)≤1/3: indeed 1−e^{−u}≤log(1+u) for u≥0 by differentiation. At s=1/3 the exponent v+(x−1)log(1−v/x) is ≥(v−v²/2)/x since log(1−a)≥−a−a²/(2(1−a)) and x−1≤x−v. Thus I(1/3)≥1/3+4/(81x)>W. The median lies strictly between x−1/3 and xe^{−1/(3x)}. This rederives the required well-known Chen–Rubin and Berg–Pedersen bounds at all ranks n=2x≥2 from R25, not a new-result claim.

**Stirling remainder.** Even the Binet and coth formulas used in R6 can be bypassed. Set B(t)=1/(e^t−1)−1/t+1/2 and R(x)=log Γ(x)−(x−1/2)log x+x−log(2π)/2. Then B(t)/t decreases from 1/12 and is >1/12−t²/720. Indeed with w=t/2 this ratio is (w coth w−1)/(4w²); strict decrease is exactly w²+w sinh w cosh w>2sinh² w, checked in R25. For the lower bound multiply coth w>1/w+w/3−w³/45 by w sinh w. The difference has coefficient at w^{2j+1}, multiplied by (2j+1)!, equal to 2j(2j−2)(4j²−16)/45, nonnegative and positive for j≥3.

For x>0,
    −R′(x)=∫₀^∞ e^{−xt}B(t)dt.
In fact the difference at x and x+1 on either side equals 1/(2x)+1/(2(x+1))−log(1+1/x) by gamma recurrence and direct integration, and both sides tend to zero (bound the digamma between log(x−1) and log x by log-convexity for x>1). Thus the R6 formula for L follows by substitution. Moreover 1/(12x)−R(x) is strictly decreasing and convex, since its negative derivative is the Laplace transform of t/12−B(t)>0. Integrating the lower bound on B(t) and using the leading Stirling formula R(∞)=0 gives 0<1/(12x)−R(x)<1/(360x³), also covering the estimates needed in R18 and the lift.

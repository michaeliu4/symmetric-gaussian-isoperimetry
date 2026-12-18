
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

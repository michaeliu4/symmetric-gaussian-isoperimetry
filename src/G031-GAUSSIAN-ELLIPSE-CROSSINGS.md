# G31. Random Gaussian ellipse crossing and exact matrix-norm reduction at half mass

14 December 2026. This is an exact reformulation and a sufficient probabilistic comparison, not a proof of the latter. All perimeters here use Gaussian probability normalization.

## Rice identity with no smoothness requirement on convex bodies

Let K⊂ℝᵖ be a centrally symmetric compact convex body with interior, ‖·‖_K its gauge, and let L=[X,Y] be a p×2 matrix with independent standard Gaussian entries. Write
    a(L)=min_{|z|=1} ‖Lz‖_K,      b(L)=max_{|z|=1} ‖Lz‖_K=‖L‖_{ℓ²₂→K}.
For injective L, a(L) is the reciprocal norm of L⁻¹:(im L,‖·‖_K)→ℓ²₂; it is zero otherwise. Let N be the number of intersections of the ellipse X cos θ+Y sin θ with ∂K for 0≤θ<π, counted by the parameter. Then
    E N=√(2π) P(K),
    P(K)=√(2/π) [Pr(a<1<b)+E (N/2−1)₊].                              (31.1)

Indeed parametrize the incident frames by x∈∂K, y∈ℝᵖ and 0≤θ<π, sending (x,y,θ) to
    L=[x,y] R_{−θ}
where R_θ is the plane rotation. This is locally Lipschitz on a rectifiable set of dimension 2p. Its tangential Jacobian is |ν_x·y|: rotating the two columns back, the x and y derivatives span Tₓ∂K×ℝᵖ and the θ derivative is (−y,x). The product Gaussian density is invariant under the column rotation. Applying the area formula with multiplicity gives E N=π P(K) E|N(0,1)|=√(2π)P(K). The incidence vectors at nonsmooth x, tangencies, or the parameter seam have null image by the same formula. At a differentiable boundary point a transverse orbit crosses from one phase to the other; the gauge is differentiable there with gradient ν/(x·ν). Thus almost surely N is finite, even by central symmetry, and positive exactly when a<1<b. This gives the second identity. The p=1 case is interpreted using counting measure on ∂K. Cylinders use their actual factor rank p.

Equivalently the exceptional noncrossing probability is
    Pr[L B₂⊂K]+Pr[K∩im L⊂L B₂]                                   (31.2)
for p≥2, where B₂ is the closed Euclidean unit disk and L has full column rank a.s. The second term is to be suppressed for p=1. Strict inclusions relative to im L make no difference by radial absolute continuity of L. In dual form b(L)=max_{v∈K°}|Lᵀv| and a(L) is the Euclidean inradius at the origin of Lᵀ K° (possibly zero), by polarity of gauges. Thus the problem concerns the circumradius and inradius of a random plane image of the polar.

## Rigidity of the crossing-count step

The correction E(N/2−1)₊ vanishes exactly for ellipsoids. For an ellipsoid the equation is quadratic on the circle, a first trigonometric harmonic in 2θ, so the count is zero or two almost surely.

Conversely a body that is not an ellipsoid has a two-dimensional central section whose squared gauge is not a quadratic form; otherwise the parallelogram identity on every pair would imply a quadratic norm by polarization. On this plane let f(θ)=‖(cos θ,sin θ)‖_K², positive on the circle ℝ/πℤ. Choose q=a+b cos(2θ)+c sin(2θ) minimizing the uniform norm of q/f−1. Existence follows by finite dimensionality. A positive constant sufficiently small already gives error less than one; the optimal error is also strictly positive since f is not quadratic. Consequently q is positive and defines a centered ellipse by its homogeneous quadratic form.

The residual must have four cyclically alternating extremal points. Indeed, otherwise its positive and negative peak sets lie in two disjoint arcs of the doubled-angle circle (if one set is empty use a constant perturbation). An affine function of (cos 2θ,sin 2θ) then strictly separates them by a chord through the two intervening gaps. Subtract a sufficiently small multiple of this function from q with the sign chosen to reduce both extrema. This strictly reduces the uniform error: use compact neighborhoods of the two peak sets with a strict sign margin and the strict error slack on the remaining compact set. The contradiction proves alternation. Radial points of the ellipse of q at those four directions are therefore alternately strictly inside and strictly outside K. An invertible plane map carries the unit circle to the ellipse preserving cyclic order up to reversal. The four strict inequalities persist in an open set of ambient frames L, of positive Gaussian probability. On that event N≥4, proving strictness.

## Ball probabilities and the two distinct comparison problems

For a p-dimensional ball of radius R>0 the nonconstant event is exactly
    λ_min(LᵀL)<R²<λ_max(LᵀL).
Its probability is √(π/2) ρ_p(R) by (31.1), since N=2 on this event. At the χ_p median this is strictly larger than 1/√2 for every finite p by the median density bound in R2, and tends to 1/√2. For p=1 it is simply exp(−R²/2).

* Dimension-free half: it would suffice to show Pr(a<1<b)≥1/√2 whenever γ_p(K)=1/2. To rule out every finite convex half minimizer attaining P≤1/√π, the weak probability inequality would already give strictness for nonellipsoids via (31.1). A stationary ellipsoid must be a sphere: at a semiaxis r_i, H−u=r_i(Σ_j r_j⁻²−1)−1/r_i. If distinct semiaxes solve the same equation, the section through them also contradicts constancy as follows. Write K={x:xᵀB x≤1}, w=|Bx|. Then H−u=(tr B−1)/w−(xᵀB³x)/w³. On the two-axis section with distinct eigenvalues λ,μ one has xᵀB³x=(λ+μ)w²−λμ. Thus H−u=(tr B−1−λ−μ)/w+λμ/w³ cannot be constant on a nontrivial interval of w.
* Fixed rank p: the ball-sharp sufficient bound has the stronger right side √(π/2) j_p(1/2). The equality case at finite p is exact at balls. The weaker dimension-free threshold cannot replace it in this fixed-rank comparison.

Neither comparison on probabilities has been proved here. Both are only sufficient because a general convex section may incur the extra crossing term in (31.1).

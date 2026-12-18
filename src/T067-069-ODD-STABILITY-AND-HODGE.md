# T67. Odd stability as a Hodge inequality; scalar and solenoidal versions

Let Σ be a smooth connected compact centrally symmetric convex stationary Gaussian hypersurface with A=∇ν, H=u−b, b>0, and suppose that the product with a free Gaussian line is evenly volume-stable. Use normalized surface Gaussian expectation E and the notation of T56. Let P∇, P⊥ be orthogonal projections of tangential vector fields in weighted L² onto gradients and onto the orthogonal divergence-free fields (including harmonic fields). Then for every smooth even function f on Σ,
    
    E(D f)² ≥ E[(1+q)|∇f|² + 2|A∇f|² − b A(∇f,∇f)]
                            −4 ‖P⊥(A∇f)‖².                  (67.1)
    
This is a necessary condition, not a claim that the solenoidal correction always vanishes. Equivalent intrinsic version:
    
    E |∇² f|² + 4‖P⊥(A∇f)‖² ≥ E[q |∇f|²+3|A∇f|²].
    
To prove it, put Z=hν+Y with h even and Y a tangential odd vector field viewed in ambient coordinates. The T56 product test gives Q₁(Z)≥0 after summing over ambient components. Using ∇^amb Z=(dh−(AY)^♭)ν+h A+∇Y and div_γ A=∇H−A X=0 with X=xᵀ, integration by parts gives
    
    Q₁(Z)=E[|∇h|²−4⟨∇h,AY⟩+|∇Y|²+|AY|²−q|Y|²].
    
The optimum over h is ∇h=2P∇(AY) because AY is odd and the even part of h supplies its entire projection. This proves the intrinsic inequality at Y=∇f; weighted Bochner with Ric_γ=I−A²−bA gives (67.1). Without product stability the V36 test Z−R x with R=E[Z⊗ν] T⁻¹ gives a modified inequality, but one must replace q by 1 in the ambient Q₁ expression and retain the nonnegative Schur cost b tr(R T Rᵀ).

With f=p=u/U, Dp=(1−q)p−B, E(Dp)²=E[(q−1)|∇p|²+2sp⟨∇s,∇p⟩]. In particular h=2λp gives for each real λ
    0≤ E Σ_i [2κ_i²+(b−8λ)κ_i+4λ²−2] (∂_i p)²
                    +2 E sp⟨∇s,∇p⟩ .                        (67.2)
This couples high principal directions of ∇p to the norm gradient ∇s. Also E|∇p|²=L+E(q−1)(p−1)² by direct integration.

**A direct Hodge bound.** Let d≥2 and suppose in addition 2q+b√(2q)≤2 everywhere. Then
    
    ‖P⊥(A∇p)‖² ≤ (1/2) E[|X|² K₀/U²].                    (67.3)
    
Indeed a smooth compact strictly convex hypersurface is diffeomorphic to a sphere by radial projection; similarly a smooth compact boundary of a convex body containing 0 in its interior. There are no harmonic one-forms for d≥2 (the weighted harmonic representative of an exact one-form is zero by integration by parts). For α=(A∇p)^♭, let ω be a closed two-form such that δ_γ ω=(P⊥ α^♯)^♭. One direct construction is to solve the weighted Hodge Laplacian on one-forms with the divergence-free right-hand side and take the exterior derivative of the solution; the solution is co-closed by applying δ_γ and integrating the resulting harmonic scalar. Solvability here is the ordinary compact elliptic Fredholm alternative with zero kernel.

By the weighted two-form Bochner identity the quadratic form of dδ_γ+δ_γd is E|∇ω|² plus the diagonal potential
    2−(κ_i+κ_j)²−b(κ_i+κ_j)      on the slot i<j.
To see the potential, ordinary two-form Ricci in a principal frame contributes H(κ_i+κ_j)−(κ_i+κ_j)² by the Gauss equation. Adding the Lie derivative associated with weight |x|²/2 gives the drift on ∇ω and the Hessian potential 2−u(κ_i+κ_j). By the extra curvature hypothesis the combined potential dominates (κ_i−κ_j)². Since dω=0,
    E Σ_{i<j}(κ_i−κ_j)² ω_{ij}² ≤ ‖P⊥(A∇p)‖².
On the other hand Codazzi and ∇²u=∇_X A+A−uA² give
    (dα)_{ij}=(κ_j−κ_i)(∇_X A)_{ij}/U .
Thus ‖P⊥(A∇p)‖²=E⟨dα,ω⟩. Apply Cauchy and use Σ_{i<j}(∇_X A)_{ij}²≤|X|² K₀/2 because all off-diagonal entries of ∇A are unchanged by subtracting ds⊗A/s. This proves (67.3). In the uncontrolled high-q regime the Bochner potential can be negative, and (67.3) is not asserted there. When [A,∇_X A]=0, the correction is identically zero by exactness of closed one-forms, without any bound on q.

## T68. A stronger two-form estimate by the odd three-form test

In T67 the extra pointwise curvature condition for (67.3) can be weakened to
    
    κ_i²+κ_j²+b(κ_i+κ_j)≤2       for all i≠j.                (68.1)
    
Indeed α is invariant as a one-form under inversion because A is invariant and p is even. Use the invariant solution ω in T67 by averaging. In ambient coordinates ω is then an even two-form annihilating the normal; the ambient three-form ν♭∧ω is odd. Applying Q₁ to its separate coefficients gives
    E|∇ω|² ≥ E Σ_{i<j}(κ_i²+κ_j²)ω_{ij}² .
This follows by differentiating along a tangent direction e_l: the ambient derivative is (A e_l)^♭∧ω + ν♭∧∇_l ω, an orthogonal sum; the first term sums in squared norm to Σ(q−κ_i²−κ_j²)ω_{ij}². Hence the weighted Hodge quadratic form in T67 dominates
    E Σ_{i<j} [2−2κ_iκ_j−b(κ_i+κ_j)]ω_{ij}² .
Under (68.1) the bracket is at least (κ_i−κ_j)², as needed. In particular q+b√(2q)≤2 suffices. The improved assertion still uses product stability.

## T69. A nonlocal remedy for a low-curvature clipping cost in V36

Let h,f be any smooth even functions in the V36 setting, S_h=E hννᵀ, T=E xνᵀ. Without a free coordinate, R27 gives T≥b I/(3−Eq). Hence V36 admits the alternative estimate
    E[(1−q)h²−|∇h|²] ≤ b tr(S_h T⁻¹ S_h)
       ≤ [√(b E(f² tr A³+A(∇f,∇f))) + √(3−Eq) E|h−qf|]² .
Use the triangle inequality for √b ‖S_h T⁻¹/²‖_F, applying V36 with h=qf and λ=1 to its main term and the T floor to the rest. This yields a squared L¹ cost for clipping a singular f=h/q on a very rare low tail. The cross term must still be paid, and this estimate is not always sharper than V36.


Audit: the ambient split for odd vector fields, Gaussian Ricci and two-form terms, Hodge projection identities and odd three-form refinement were checked directly. These are conditional inequalities for bodies minimizing with an added free line; high-curvature pairs remain uncontrolled by the stated Hodge bound.

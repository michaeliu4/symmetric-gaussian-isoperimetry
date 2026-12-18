# T79. Rank-three conformal gates and the automatic-square obstruction

Suppose Σ is a smooth connected closed centrally symmetric convex hypersurface of dimension 2, H=u−b. Use **unweighted** area dA in this section, K=det A (intrinsic Gauss curvature), δ²=(κ₁−κ₂)²=q−2K, X=xᵀ, G=|X|², t=|x|², Y=AX, e=uH. Then:

* Under ordinary even Gaussian volume stability,
      ∫(1+δ²) dA ≤16π+¼∫G dA.                                         (79.1)
* Under stability after product with a free Gaussian line, the odd test separately gives
      ∫δ² dA ≤¼∫G dA.                                                 (79.2)
  But for strictly positive principal curvatures (79.2) is automatic even **without** stability, by (79.3) below. Thus (79.2) alone should not be used as evidence of a rigidity step.

**Proof.** By classical uniformization of the topological sphere there is an antipodal conformal diffeomorphism Φ:Σ→S². Indeed the induced fixed-point-free antiholomorphic involution on S² can be conjugated by a Möbius map to interchange 0,∞; it is then z↦c/z̄ for real c<0 and another dilation gives c=−1. Applying Q₁ to the odd map e^{t/4}Φ and summing components gives ∫(2J+G/4−q)≥0 with J the Jacobian of Φ; ∫J=∫K=4π. This gives (79.2).

For ordinary stability use the even Veronese immersion V=√(3/2)(ΦΦᵀ−I/3) in the unit sphere of traceless symmetric 3×3 matrices. Its induced metric g₀=3Φ* g_round has area 12π and Δ₀ V=−2V from the quadratic spherical harmonics. Choose a vector a of length <1 so the sphere conformal map T_a with distortion λ=√(1−|a|²)/(1+a·V) centers T_a(V) against e^{−t/4}dA. Explicitly if a=h v with v unit, preserve the v⊥ component up to the factor λ, and replace the v coordinate z by (z+h)/(1+h z). At a=0 this is identity. By atomlessness, the normalized mean map extends continuously to the identity on the boundary sphere of the parameter ball, so attains 0. The energy satisfies
    Δ₀ log(1+a·V)=λ²−1+[|a|²−(a·V)²−|∇₀(a·V)|²]/(1+a·V)² ≥λ²−1.
Thus ∫|∇T_a(V)|² dA=2∫λ² dA₀≤24π by conformal invariance in dimension two. The centered even map e^{t/4}T_a(V) is admissible for Q. Its component sum gives ∫(1+q)≤24π+¼∫G, as desired.

**Automatic identity.** Assume K>0. Let C=∇A, choose any orthonormal principal frame, and put
    B_i=X_i/2−(1/κ_i+1/κ_j)C_{ijj},   j≠i,      ℬ=Σ_i B_i² .
The sum is frame independent. The positive-matrix log-determinant rule applied to D A=(1−q)A−bA² gives
    Δ log K=(2−e)−δ²+X log K−Σ_{ijk} C_{ijk}²/(κ_j κ_k).
By full symmetry of C and C_{iii}+C_{ijj}=κ_i X_i, the last two terms are exactly G/4−ℬ: the i block contributes X_i z_i−z_i² for z_i=(1/κ_i+1/κ_j) C_{ijj}. Since 2−e=Δ(t/2), this gives
    G/4−δ²=ℬ+Δ(log K−t/2),        ∫(G/4−δ²)dA=∫ℬ dA.                   (79.3)
Independently H>0 and the 2×2 characteristic identity A²=H A−K I give
    Δ log H=1−e/2−uδ²/(2H)+G/4−Gδ²/(4H²),
    ∫G dA=∫δ²(2u/H+G/H²)dA.
Thus at K>0 the integral of δ²[1−b/H−G/(2H²)] is nonpositive identically, not an additional restriction from stability. Also ∫uδ²=∫A(X,X) follows by integrating ΔH and div(H X).

**Weighted refinement.** Write J=e^{2l}, so Δl=K−J. For every smooth even scalar f the free-line test e^{t/4}f Φ gives
    ∫[|∇f|²+(ℬ+Δp) f²]dA ≥0,                 p=log K−3t/4−2l,           (79.4)
by expanding the derivative, using (79.3) and integrating the cross term f Xf. Taking f=e^p gives ∫e^{2p}|∇p|²≤∫e^{2p}ℬ. The correction is not automatic from (79.3) alone. The density involves the conformal uniformizer J as well as K; no global estimate of its gradients is obtained here. In particular these statements do not classify triaxial contacts.

## T80. Principal-frame pressure potential, localization of minima and an eikonal bound

Let Σ be as in T79 with K>0, and put
    ℓ=log K−t/2,      p₀=2 log H−t/2,      α=δ²/H²=1−4K/H² .
These identities require no stability, odd free-line extension or coordinate symmetry. On the nonumbilic locus there is an exact elliptic equation

    div( K ∇ℓ / δ² ) = −K .                                             (80.1)

Indeed, in a local orthonormal principal frame e₁,e₂ and with C=∇A,
    ∂_i ℓ=(κ_i−κ_j) C_{ijj}/K= (δ²/K) div e_i,       j≠i,
using ∂_i H=κ_i X_i and Codazzi. Hence K∇ℓ/δ²=(div e₁)e₁+(div e₂)e₂. The divergence of this last field is −K by the surface Gauss equation: with ω(v)=⟨∇_v e₁,e₂⟩ it is e₁ ω(e₂)−e₂ ω(e₁)+ω(e₁)²+ω(e₂)²=dω(e₁,e₂). No distributional assertion through umbilics is needed. All global minima of ℓ occur at umbilics by the second derivative test.

Furthermore
    |∇p₀|²=αG,         Δp₀=(1−α)G/2−uH α,       ℓ=p₀+log(1−α)−log4 .   (80.2)
Indeed ∇p₀=(2A/H−I)X, whose matrix squares to αI, and Δ log H is in T79. Critical points of p₀ are exactly the radial poles (X=0) and umbilics, and a local maximum must be a radial pole by the Laplacian at umbilics. If c=min p₀, then c=min ℓ+log4 by evaluation at any minimum of ℓ. Consequently

    |∇p₀|²≤ G [1−exp(c−p₀)] .                                           (80.3)

It follows that 2 arcosh(exp((p₀−c)/2)) is 1-Lipschitz for the intrinsic length element √G ds. To justify at the minimum, first replace c by c−ε in the displayed transformation, apply the differential bound, and then let ε↓0. Along any segment of an X-trajectory from a minimizing umbilic x₀ to x (in either direction), this gives

    exp((t−t₀)/4) ≤ H/H₀ ≤ [1+exp((t−t₀)/2)]/2 ,                       (80.4)

since √G ds=|dt|/2 on such a segment. By continuity this applies also at limiting endpoints, and in the mirror-symmetric situation to any monotone mirror arc containing such an umbilic. The lower inequality is the minimum property; the upper one is a first-order restriction from the curvature-line equation.

At any umbilic, ℓ has isotropic Hessian. To see this use an arbitrary oriented orthonormal frame geodesic at the point and write a=(A₁₁−A₂₂)/2, c₁=A₁₂. The principal directions rotate by half the argument of a+i c₁. Thus in this frame
    K ∇ℓ= 2( a∂₂ c₁−c₁∂₂ a, −a∂₁ c₁+c₁∂₁ a ) + O(a²+c₁²),
by (80.1)'s frame formula, where the smooth connection of the original frame contributes the error. The identity extends through zeros (both sides there vanish) and shows
    ∇²ℓ= [2 det(∇(a,c₁))/K] I
at the point. At a nondegenerate minimizing umbilic the principal line field therefore has local index +1/2. These statements have not been converted into an exclusion of triaxial cores or a universal support bound.

Independent internal check: the conformal energy comparison and Gaussian centering, the weighted free-line reserve, the automatic unweighted Codazzi square, and the principal-frame divergence and isotropic Hessian identity were verified. There is no conclusion selecting a globally minimizing shape.

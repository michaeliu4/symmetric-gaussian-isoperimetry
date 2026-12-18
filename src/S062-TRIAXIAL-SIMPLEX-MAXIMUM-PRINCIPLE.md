# S62. Affine gradient max principle on the closed Gauss simplex, rank three

Assume a compact smooth strictly positively curved even-stable stationary core of essential ambient rank three, in the triaxial case of S27–28; H=tr A=u−b. By S27 put it in unconditional axes and **reverse S28's indexing** so
    0<a₁<a₂<a₃,   a_i=x_i/ν_i .
These quotients are smooth positive up to the mirrors. Strictness at an intervening mirror follows by Hopf on the open angular quadrant; at the intersection of the two relevant mirrors the rotation Jacobi field has vanishing order exactly two. Indeed its leading term is harmonic in an orthogonal frame, vanishes on those two lines, and has fixed strict sign inside the quadrant, so the only possible order is two.

Write Π=I−ννᵀ, M=Πdiag(a)Π and B=A⁻¹ on the tangent plane. At any global maximum of
                         ζ=(a₂−a₁)/(a₃−a₂)
one has, for some real α,
    B=M+α X⊗X,             H+α(uH−1)≤0 .                         (62.1)
At any minimum the inequality reverses. The formulas are valid at mirrors and poles as well as at interior octant directions. At a maximum, uH=1 is impossible, and uH>1 forces α<−1/u, hence A≽R=Πdiag(1/a)Π by R⁻¹=M−X⊗X/u. If 0<uH<1 at the maximum, α>0 instead. This is a critical-point restriction, not an exclusion.

**Proof, including boundary.** Use the homogeneous degree-one support function h on ℝ³, and the smooth function g(y)=h(√y₁,√y₂,√y₃) on the closed positive cone away from the origin, smooth to its faces by unconditionality. Work at y_i=ν_i², ∑ y_i=1. Then a=2∇g, u=y·a, and Ξ=∇a is symmetric with Ξ y=−a/2. With D=diag(ν), the ambient extension of B with null vector ν is
                     B=diag(a)+2D Ξ D.
Set c=ζ at a global maximum, β=(−1,1+c,−c), f=β·a. The function f is nonpositive, with f=0 here. Thus β·1=β·a=0, f_i=∂_i f=0 on the active slots y_i>0 and f_i≤0 on the remaining slots. The active Hessian (f_ij) is negative semidefinite since f has a maximum also along the open face of the full cone by homogeneity.

Modify Ξ only in the inactive diagonal slots by replacing Ξ_ii with Ξ_ii−f_i/β_i. This leaves B unchanged and gives a symmetric matrix Ξ* with Ξ*β=0, Ξ*y=−a/2. As β⊥=span{1,a}, these conditions give exactly
    2Ξ*=−a⊗1−1⊗a+u 1⊗1+α(a−u1)⊗(a−u1).
Consequently B=M+α X⊗X, X=D(a−u1).

Differentiate the scalar equation
                   tr B−H e₂(B)=0
in the β direction on ∑ y_i=1, with e₂ the second elementary symmetric polynomial (determinant on the tangent plane). This is legitimate even if β points through a face: tr B and e₂(B) have smooth formulas in y alone, since the only off-diagonal terms involved are squares 4y_i y_j Ξ_ij². Derivatives of the identity at boundary points agree by extension from the interior. Also ∂_β H=(β·a)/2=0. First freeze a and Ξ* and vary y along β. Then u stays fixed on this formal variation, and B=M+α X⊗X persists. In particular, putting w=a₁a₂a₃ and v_i=1/a_i,
    tr B=∑a_i−u+α(y·a²−u²),   e₂(B)=w[(1+αu)(y·v)−α].
These are polynomial identities on the simplex (or use the tangent determinant lemma), so the frozen derivative of tr B−H e₂(B) is
    (a₂−a₁)(a₃−a₁)[H+α(uH−1)]
by β·a²=w β·v=−(a₂−a₁)(a₃−a₁).

The remaining derivative is the ordinary matrix differential at B in the symmetric direction
                 3 diag(f_i)+2D(f_ij)D .
Indeed ∂_β a_i=f_i, ∂_β Ξ_ij=f_ij by third-derivative symmetry; restoring the inactive diagonal slots adds 2β_i(Ξ_ii−Ξ*_ii)=2f_i. No off-diagonal correction occurs since Ξ−Ξ* is diagonal. The displayed matrix is negative semidefinite and kills ν by homogeneity (∇²f)y=−3∇f/2. On the tangent plane the differential of tr B−H e₂(B) is contraction against −e₂(B)A², negative definite. Thus the remaining derivative is nonnegative. Since the total derivative is zero, (62.1) follows. The proof at a minimum reverses both signs. At a pole X=0 the coefficient α is understood through Ξ*, not determined by B alone.

Independent internal audit: inactive-slot adjustment, frozen determinant derivative and tangent sign all checked. For an interior maximizer with G>0 and uH>1, positivity of B further gives H>∑ν_i²/a_i by the Schur complement; A−R is positive rank one along RX. This does not give a profile comparison.

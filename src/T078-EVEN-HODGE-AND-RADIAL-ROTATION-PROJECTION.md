# T78. Even Hodge dual and a radial rotation-module Schur complement

Assume smooth compact connected centrally symmetric Σ, H=u−b, and ordinary even volume stability. No product is needed. For an odd tangent field Z such that E(ν∧Z)=0 as an ambient two-form, use even centered scalar components of ν∧Z. Direct differentiation gives

    0≤ Q(ν∧Z) = E[|∇Z|²−|A Z|²−|Z|²].                              (78.1)

Indeed the derivative in direction e_i is A e_i∧Z+ν∧∇_i Z, and the sum of squared norms of the first terms is q|Z|²−|A Z|². In particular the weighted Bochner formula with Ric_γ=I−bA−A² gives

    E(Df)² ≥ E⟨(2I−bA)∇f,∇f⟩,                                       (78.2)

for any even f orthogonal to all components of Ψ=ν∧X. The centering condition follows by integrating the tangential field Kν for constant skew K, since div_γ(Kν)=Kx·ν. In components E(ν∧∇f)=E(f ν∧X), consistent with the same sign convention for both wedges.

All functions f=a(t)+u c(t) obey this orthogonality. In fact E a(t) Ψ=0 by the ambient divergence theorem, since a(t)Kx is divergence-free for Gaussian measure. Also Z=(Kx)^T has div_γ Z=b Kx·ν and Zt=−2u Kx·ν, so E u c(t) Ψ=0 by integration against an antiderivative. Thus the more general odd fields Z=c(t)Y+[a(t)+u k(t)]X, Y=∇u, have centered wedge too, using ∇(u c(t))=cY+2u c′X. Pure radial multiples of X give only a ground-state identity since the components of Ψ satisfy LΨ=0 for L=D+1+q.

When T=2I−bA is everywhere positive definite, (78.2) yields a projected Brascamp–Lieb comparison. With Π the orthogonal projection onto the span of the components of D^{-1} Ψ (the inverse on the mean-zero space), every smooth even h satisfies

    Var h−‖Π h‖² ≤ E⟨T^{-1}∇h,∇h⟩ .

Indeed invert D on h−Eh−Πh and apply integration by parts, weighted Cauchy and (78.2). Equality occurs at h=t−bu: D(t/2)=d−h, T X=∇h, and Πh=0 by E tΨ=0. In an unconditional body Πh vanishes for all mirror-invariant h by parity. Positivity of T is not automatic from the standing hypotheses.

**Sharp rotation projection.** For any scalar smooth centered even test B define, conditionally on t,
    M_{ij}(t)=E[G Ψ_i Ψ_j | t],    R_i(t)=E[Ψ_i X B−B X Ψ_i | t],
where i,j range over all ambient rotation components. Then

    Q(B) ≥ E Rᵀ M⁺R,                                                    (78.3)

with R in the range of M a.e. and ⁺ denoting the Moore–Penrose inverse. Indeed each multiplier a_i(t) Ψ_i is centered, and
    Q(B,a_iΨ_i)=2 E a_i′ R_i,
    Q(Σ a_i Ψ_i)=4 E (a′)ᵀ M a′ .
For the second formula the skew Wronskian Ψ_i∇Ψ_j−Ψ_j∇Ψ_i has zero Gaussian divergence since LΨ_i=LΨ_j=0. Its contraction against X therefore integrates to zero against every radial multiplier. Complete the square in arbitrary a′. More explicitly continuous choices a′ approximate bounded Borel choices in L² of the t law, since the unconditioned coefficients are bounded. Take 2a′=(M+δI)^{-1}R in Q(B−Σa_iΨ_i), and let δ decrease to zero. Finiteness forces the stated range condition, and monotone convergence in eigenvalues yields (78.3).

For the trace-only version, take B=ν∧[c(t)Y+u k(t)X], optimize against scalar a(t) Ψ, and set C=(∇_X A)(X,X). Then

    Q(B) ≥ E [E(Φ|t)²/E(G²|t)], 
    Φ=c C + (2c′+k)G A(X,X) + 2u k′ G² .                              (78.4)

At zero denominator take zero. The cross term is obtained by differentiating the two wedge factors and taking Ψ·∂_X B−B·∂_X Ψ; normal-slot derivative terms cancel and ∇_X X=(I−uA)X. For k=2c′ this is the gradient test f=u c(t); k=0 gives the particularly short left side
    E[c²((Du)²−2|Y|²+b A(Y,Y))+4cc′ Du A(X,X)+4c′² G|Y|²].
Indeed the intrinsic operator associated to (78.1), applied to Y, is −∇Du−(2I−bA)Y by Bochner commutation. Integrate its dot product with c²Y, adding the ground-state term |∇c|²|Y|². These are necessary conditions only; no global rigidity step follows here.

Internal audit independently checked the full projection, including conditioning, the radial Wronskian, and the equality example. Positivity of T is needed only for the projected Brascamp–Lieb inequality.

# T109 working paper: attempting to force vanishing support at signed late contacts

**Internal check:** Rank independently cold-read T109 conditional on T108 and V7b/V8, including the one-eigenvalue clip, its exceptional Codazzi derivative, cutoff primitive, signed moment and inverse-moment calibration, and the final trace projection. Scope is the specified adjacent late sequence with bounded-below support; the argument forces $U\to0$ in that sequence but does not yet exclude $U\to0$.

### T108 addendum on signed bootstrap and ties

Use V41's planar projection obstruction with the established planar half theorem, not the convex slice argument in V42 for a signed chamber. For p=max |κ_i|/s one has z−a²≤5(1−p²) by |a|≥p³−(1−p²)^{3/2} when the latter is positive, and ≤10(1−√z) follows. Thus V41's rank-two argument has a signed version. Once N₀=(q−√(tr A⁴))^{1/2} concentrates at positive mean and Ew²=o(1), one can alternatively conclude from Q_c(N₀)=o(1) by (108.1) and E(1+q)(N₀−EN₀)²=o(1) that Eq→1. In the M-equation keep an actual convex subgradient contraction at ties, not a lower numerical substitute when taking differences. For example regularize M by isotropic mollification on symmetric matrices and use the limiting invariant subgradient: averaging within each tied absolute-value block is automatic from the singular-value formula, equivalently one may mollify the same singular-value norm in the ambient full matrix space to respect left-right symmetry. The distributional Hessian term is a nonnegative measure by the convex chain rule and the regularized first gradients are uniformly bounded; after pullback to the surface they converge to the common gradient a.e. on tie sets by tangential differentiation there. There is no need to square a singular Hessian.

## T109. Signed contacts cannot keep positive limiting support in the adjacent regime

**Statement.** Under T107's hypotheses of adjacent late nonconvex contacts, with the orientation H=u+b and U=Eu>0, one has U→0. This improves T107–108 without addressing the case U→0. The proof adapts V8 of Variations using a geometric spectral truncation. More generally assume the same stationary regularity, stability, cutoff, mass and perimeter inputs as T108, U=o(√d), b comparable with 1/√d, together with

    √π (γ(E)−1/2)=−1/(3√d)+o(1/√d),   √πP=1−1/(6d)+o(1/d).   (109.1)

These two relations hold in T107 by the rank expansion there and log(√π C_k)=1/(12k)+O(k^{-2}).

### A. Localization at a signed spectrum

Suppose U≥c₀>0. Then η=O(b); as before V9 and the preliminary signed bootstrap give s→1 in L², Z→0. The entire proof by contradiction B≫b² in T108 §§A,B works unchanged: η=O(b)=o(√B) suffices. Thus B=O(b²), and (108.4) now gives

    EM³=O(b^{3/2}),   J=O(b²),   Var M=O(b²),   c=EM=O(√b).
    E|q−1|M=O(b^{3/2}).                                         (109.2)

For the second line use (108.1)–(108.2) and the negative-part estimate preceding (108.5).

Write D₀=|∇A|²−|∇M|², nonnegative. By (108.3) the full positive gradient production in the equation for F at ε=1 dominates a fixed multiple of D₀/F. Retain a small fraction of this in (108.6) (there is strict room between 1.995 and 1.99). The lower-bound argument for that display gives, this time to error O(b²),

    E[D₀/(1+N)] = O(b²).                                        (109.3)

For clarity, on fixed bounded s ranges the replacements of F,G in that proof now cost only O(b²), since their L² variation is O(b) by (109.2) and 1−q is O(b) in L² there, with mean O(b²) there; the bad large-s set M>s/2 has q mass O(b²), the complementary far tail integrand is coercive, and the cubic and defect terms in the F equation cost O(b²).

For any fixed C, we also have

    E[|∇M|² ; M≤C√b]=O_C(b²).                                 (109.4)

Indeed D M≥(1−q)M−bM² in distributions. Test by the nonnegative function min(M,C√b), and use (109.2). At noncompact or singular ends the integration by parts uses χ² times this test, so on M>C√b it might seem to incur an uncontrolled ∇M·∇χ term. One may instead apply the same drift to a convex primitive of min(M,C√b), and integrate D of that primitive against a cutoff with a controlled Laplacian as detailed next.

Indeed the ordinary smooth regularity input (apart from the possible origin, a singular set of codimension at least seven within the boundary, in high dimension) and the local upper area bound μ(B_ρ)≤C ρ^d on compact sets suffice. With d fixed and large first cut off infinity by a radial cutoff at distance L, whose ambient Hessian and (1+|x|)-weighted first derivatives are bounded uniformly and supported outside B_L. Near the singular set inside B_{2L}, cover by finitely many balls with arbitrarily small sum of ρ^{d−4}, thinning within each dyadic radius class by maximal disjoint selection and inflating by a fixed factor to preserve coverage. For a smooth product of the associated zero-to-one cutoffs the first and second derivatives at a point are bounded by C/ρ and C/ρ² with ρ the smallest active radius: the overlap within one scale is bounded and the geometric series sums. Thus their squared integrals on the regular boundary can be made arbitrarily small. The identity Dχ=tr_T Hess_{amb}χ−(x+bν)·∇_{amb}χ implies the same for Dχ. Constants may depend on L and dimension because this is only an exhaustion for fixed hypersurface. For the primitive 0≤Φ(M)≤C√b M we get EΦ(M)Dχ→0 by Cauchy. Its drift inequality DΦ(M)≥−C√b(|q−1|M+b M²)+1_{M≤C√b}|∇M|² then gives (109.4) by Fatou.

### B. A one-eigenvalue truncation

Choose a large constant C with c≤C√b/2 and let ℓ=C√b. Replace only the largest absolute principal curvature, preserving its sign, by the smaller of its magnitude and max(ℓ,|κ₂|); leave all other eigenvalues unchanged. Call the resulting tangent tensor B₀. The rule is continuous across ties and locally Lipschitz. It is dimension-freely Lipschitz: on simple diagonal matrices the eigenvalue derivative has norm ≤√2, while on off-diagonal perturbations the divided differences have magnitude at most one. Equivalently apply the spectral projection formula on generic segments and pass to the limit. Set B₁=B₀/max(1,|B₀|/2), regarding it as an ambient matrix with B₁ν=0. Then

    E|B₁−A|²=O(b²),      E |∇^{amb}B₁|²=O(b²),
    E tr B₁⁴=O(b²).                                             (109.5)

The error claim uses E M² 1_{M>ℓ}=O(b²) from (109.2) and E q 1_{s>2}=O(b²). The fourth moment uses tr B₁⁴≤min(1,16/|B₀|⁴) tr A⁴ and more simply tr B₁⁴≤tr A⁴ on s≤2, tr B₁⁴≤16 otherwise. The ambient normal-block gradient cost 2 tr(A² B₁²) is bounded by 2 tr A⁴ on s≤2 and 8q otherwise.

For the intrinsic gradient, (109.3) controls all the Codazzi blocks except possibly C_{111}, C_{ijk}=∇_i A_{jk}. Indeed for j>1 the squared dual norm of ∂_j M in its block is (|p|²+2p_j²)/3≤2/3. In the first block the full norm minus (p·v)² controls the sum of squares of all remaining entries simply by |p|≤1 and their weight 3. On |κ₁|>ℓ with a unique top magnitude, the derivative of B₀ in the C_{111} direction vanishes, so only these controlled blocks are needed. At a tie p₁²≤1/(1+w₂)<.6 for large R, giving control of the whole block. On |κ₁|≤ℓ one has M≤√R ℓ and (109.4) supplies the missing bound. The derivative of the final radial projection has norm ≤min(1,2/|B₀|), enough to pay the weight 1/(1+N) in (109.3) since |B₀|≥N. These facts prove (109.5), including on threshold levels by a.e. tangential differentiation.

### C. Ambient alignment and transfer

Let T=E x⊗ν and S=Eν⊗ν. We have E A=T+bS, T symmetric, E x⊗x=I−S−bT. By ordinary even stability on B₁−EB₁, (109.5) gives E‖A−EA‖²=O(b²). Thus E‖A−T‖²=O(b²) and tr T⁴=O(b²) by Jensen on B₁ and the Frobenius bound on T−EB₁. In particular tr T²=O(1), tr |T|³=O(b), and

    1+O(b²)=‖EA‖²=tr T²+2b tr(TS)+O(b²),
    0≤E|ν−Tx|²=1−tr T²−tr(T² S)−b tr T³.

Since |tr(TS)|≤√tr(T² S), these imply tr(T² S)=O(b²), tr T²=1+O(b²), E|ν−Tx|²=O(b²). Taking the trace norm of E(ν−Tx)⊗(ν−Tx)=S−T²−TST−bT³ gives ‖S−T²‖_* =O(b²).

Apply the analytic transfer in Variations V8: the quadratic sublevel K of x·Tx at the chamber's mass has P≥P_γ(K)−o(1/d). We specify the changes because V8 as originally stated assumes a positive spectrum and smooth compactness.

* All its moment hypotheses just proved have b² comparable to 1/d. Its even Poincaré test needs only ordinary stability. In the equation for the centered quadratic f change the sign of the O(b) term; all norm bounds and (V8.1) remain unchanged. The expansion V7b is for signed real weights (the proof uses the Gaussian product transform with denominators of modulus at least one).
* For the inverse moments of W=|Tx|², the estimates tr T²=1+O(1/d) and tr T⁴=O(1/d) imply at least c d eigenvalues have magnitude ≥c/√d by Cauchy on the complement of the small coordinates. Hence W dominates a constant times χ²_{⌊c d⌋}/d. The calibration Tx/√W has no singular flux: approximate its denominator by √(W+ε²); dominated convergence is applicable to the Gaussian ambient divergence by these inverse moments. On the surface W=0 lies in a linear subspace of codimension ≥2, hence is surface-null. Coarea cuts and Gaussian divergence hold for the finite-perimeter chamber by truncation, with the same estimates as V8.
* For the entropy input, Brendle arXiv:1908.10360v3 Corollary 2 states the result on compact smooth submanifolds without boundary. Every test supported on a compact subset of the regular locus extends to this setting by embedding that subset unchanged into a compact boundaryless submanifold in one extra dimension. Explicitly, choose a smooth exhaustion cutoff a=0 on a neighborhood of the subset, a=2 off a slightly larger compact subset of the regular locus, with 1 regular. In the product with the real line take the level a(x)²+(t+1)²=1, retaining the sheet t=0 near the test. This is smooth compact and agrees with the original submanifold there. Extend the test by zero and regularize its square by adding a positive constant tending to zero. The formula after rescaling and probability normalization is exactly V8's defective entropy inequality, using the original P. Extend by scalar truncation, capacity cutoffs and lower semicontinuity to the two tests there. Their gradients are square-integrable by the alignment just proved, so the uniform integrability argument of V8 applies. This compact-extension argument does not require geometric control near the singular set beyond the regular cutoffs.
* The remaining rearrangement and calibration computations of V8 use only these estimates and the threshold at equal mass. The sign in div_γ(Tx/√W)=−√2 f/√W−(x·T³x)/W^{3/2} is unchanged.

Finally let s_i=tr((T/‖T‖)^i). Here s₂=1, s₄=O(1/d), s₁=O(1) if U is bounded, and in general s₁=o(√d). Projection of the vector of squared eigenvalues onto the constant vector and the vector of eigenvalues gives

    s₄≥1/(d+1)+(s₃−s₁/(d+1))²/(1−s₁²/(d+1))=1/d+s₃²+o(1/d)

with the last equality referring to the displayed lower bound. By V7b at δ=γ(E)−1/2,

    √π P ≥ 1−πδ²−(√π/3)δs₃+s₄/4−7s₃²/36+o(1/d)
          ≥ 1−(3π/2)δ²+1/(4d)+o(1/d).

The last step completes the square in s₃. This contradicts (109.1). Thus no subsequence with U≥c₀ can remain after T107. The residual case U→0, in which η=b/U is no longer O(b), is deliberately left open.

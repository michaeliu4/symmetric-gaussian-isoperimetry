# T117. Signed planar projection by an invariant normal transport

**Purpose.** This replaces the sole planar-half-profile input of T110B/T114 by a direct argument valid at every mass. In particular it does not require convexity of approximating slices, integer multiplicity of any limiting varifold, or a planar classification theorem. Use T114's stationary, capacity and nearest-foot hypotheses. Only the two-plane alternative reached in T110B is being excluded, not arbitrary planar varifold limits.

Assume d→∞, H=u+b with b→0 (either sign), P≤1/√π+o(1), and no hypothesis on the masses. The nearest-foot area estimate and ψ≤1 give

    max(γ(chamber),1−γ(chamber)) ≤ P ∫₀^∞ exp(|b|t−t²/2) dt ≤ 1/√2+o(1).

Take a subsequence on which the masses and perimeters tend to limits strictly between zero and one. The T114 angular frame and signed drift arguments through (110.2) use no mass limit. In particular Eq≤1+o(1), E s³=E s+o(1), E K=o(1).

## A. BV shadow and exclusion of line collapse

When E|ν_{L⊥}|²→0 in a fixed distinguished dimension l=1 or 2 (rotate the varying spaces to the first coordinates), write y=P_L x, w=P_L ν. The Gaussian conditional indicator average over y's complementary coordinates has bounded Gaussian BV norm in y by projection, and its L¹ distance to the full indicator tends to zero by the ordinary Gaussian fiber Cheeger inequality and slicing: the total fiber perimeter is P E|ν_{L⊥}|=o(1). More explicitly the conditional L¹ deviation is 2p(1−p) for a fiber of mass p, bounded by an absolute constant times the fiber perimeter. Local BV compactness and Gaussian tails thus give convergence along a subsequence to a centrally symmetric indicator 1_D(y) of the limiting mass, with Gaussian perimeter at most lim P. The projected conditional averages are bounded by one, with integrated p(1−p) tending to zero.

If l=1 then the single y coordinate has E y²=1−E w²−b E y w→0, by the drift on y². For a smooth compact vector field in y alone, the projected Gaussian BV flux is the limit of the boundary integrals P E w φ(y), so the distributional derivative of 1_D is supported at 0. The indicator is constant on each half-line and symmetric, contrary to the limiting mass. This excludes the line case, hence m=E s stays bounded below: otherwise Eq≤√(Es Es³)→0, and even stability of the centered normal projector gives 1−‖Eννᵀ‖²≤2Eq, forcing line collapse.

## B. Transport from a signed rank-two projection

If EN₀→0 in T110B, its signed projection argument, now using the preceding lower bound for m, gives an l=2 plane L and a fixed sign σ along a subsequence with

    E|ν_{L⊥}|²→0,   E q|ν_{L⊥}|²→0,   E q ‖A/s+aννᵀ−σP_L‖²→0.

Here a=tr(A/s)³, and ratios at s=0 are immaterial. Contraction with ν yields E q(a−σ)²→0. Reverse the chamber to its complement if necessary so σ=1. This merely changes the sign of b. Then

    E‖A−s(P_L−ννᵀ)‖²→0.                                    (117.1)

In the distinguished plane let J be a quarter rotation and extend it by zero outside. Pass to a weak limit of the joint laws of (y,w,s) under E; call the limit μ. Tightness follows from bounded coordinate second moments and Eq=O(1). We have |w|=1 a.s.; set τ=Jw, z=y·w. All tests below are smooth, compactly supported in y, smooth in w on a neighborhood of the closed unit disk. Bounded second moments justify limits of terms growing at most linearly in y or s. The tests in the original dimension are justified by ordinary cutoffs.

Gaussian surface divergence of the tangential projection of a planar vector field φ(y,w) gives

    ∫ [ τ·D_y φ[τ] + s τ·D_w φ[τ] − y·φ ] dμ = 0.            (117.2)

Indeed the tangential trace on y tends to I−wwᵀ=ττᵀ, the trace on w uses (117.1), and the extra mean-curvature term −b w·φ vanishes. The exact tangent field Jν has ordinary divergence tr(JA)=0. Testing its Gaussian divergence after multiplication by g(y,w) gives

    ∫ [ D_y g[τ] + s D_w g[τ] − (y·τ)g ] dμ = 0.             (117.3)

Take g=τ·φ in (117.3), with D_w τ[τ]=−w on the unit circle. Subtract (117.2). This gives ∫(z−s)w·φ dμ=0 for every such φ, hence E_μ[s | y,w]=z. Thus z≥0 and ∫z dμ=lim m>0.

Write μ₀ for the (y,w) marginal. Equation (117.3) is now the exact transport identity for the vector field

    V:      ẏ=τ,       ẇ=z τ.

In particular the locally finite measure exp(|y|²/2)μ₀ is invariant for V: the derivative of |y|²/2 along V is y·τ, canceling the last term in (117.3). The first integral z exp(−|y|²/2) is constant along each trajectory. The component z=0 need not be excluded.

## C. A single periodic trajectory suffices

Let r=|y| and θ=arg y. On z>0 the angle increases at speed z/r². The measure

    dω = 1_{z>0} (z/r²) exp(r²/2) dμ₀

is nonzero and invariant for the field (r²/z)V, which runs at unit angular speed. Indeed test the preceding transport identity on compact subsets of z>0. Both flows are complete there because the positive first integral restricts r to a compact interval away from zero and bounds z away from zero on each orbit. Invariance follows by differentiating tests composed with the flow; over any bounded time interval the inverse images of a compact test support remain in a compact subset of z>0 by the same first integral.

Test projected Gaussian BV flux with exp(r²/2)ψ(r,θ)y/r², supported away from zero. Cancelling the density yields, with P₀=lim P,

    ∫ 1_D(r,θ) ∂ᵣψ dr dθ = 2π P₀ ∫ ψ(r,θ) dω.                (117.4)

Thus almost every ray section is an initial interval (possibly empty or full), since its indicator has nonpositive radial derivative. Its finite positive endpoint is a single number R(θ), with R(θ+π)=R(θ) a.e. by central symmetry. Equation (117.4) says that the pushforward of 2πP₀ω under (r,θ) is exactly the radial graph measure dθ δ_{R(θ)} for 0<R(θ)<∞. In particular ω is finite and supported on this graph in the measure sense.

By invariance and Fubini, for ω-almost every starting point the complete orbit run at unit angular speed has r(θ)=R(θ) for almost every θ along the entire lifted real angle line. Choose one such orbit. Its radius is smooth and π-periodic by continuity. The normal w is determined by its tangent and z>0; in particular w(θ+π)=−w(θ). Its lifted normal angle α differs from θ by a π-periodic angle in (−π/2,π/2), and dα/dθ=r²>0. Thus the support function h(α)=z is positive and π-periodic. Since dy/dα=τ/h, writing y=h w+h′τ gives

    h″+h=1/h.

As in V42, v=(h²)′ has mean zero and satisfies v″+(4−2/h²)v=0. The π-periodic Wirtinger inequality forces v=0, whence h=1, r=1. The orbit agrees with R almost everywhere, so D is the unit disk. Its Gaussian perimeter exp(−1/2)>1/√π contradicts lower semicontinuity.

The alternative EN₀→0 is therefore impossible. The final cutoff D log s argument of T110B now gives s→1 in L² exactly as before. This proves the all-mass signed bootstrap with no planar isoperimetric input. Only the specially aligned projection (117.1) was used; for a general collapsing projected surface the scalar conditional identity would require separate justification.

**Internal scope check.** The coordinator checked the signed divergence and invariant time change. The omitted z=0 part contributes zero radial flux; the nonzero finite measure ω has rotation-invariant angular pushforward, so the radial graph has a finite positive endpoint at almost every angle. The argument excludes this aligned collapse, not arbitrary signed projections.

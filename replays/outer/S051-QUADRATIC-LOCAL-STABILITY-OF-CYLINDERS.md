# S51. Quadratic local stability of round cylinders, including arbitrary BV competitors

**Internally checked, in the stated fixed-cylinder scope.** Fix n≥2, 1≤k≤n and radius ρ>0. Assume k−1<ρ²<k+1 if k≥2. For k=1 take any ρ>0. Let K=B_k(ρ)×R^{n−k}. For all symmetric Gaussian finite-perimeter sets E of the same mass as K and sufficiently close in Gaussian measure to its rotation orbit,
    P(E)−P(K) ≥ c inf_O γ(E△OK)²                                     (51.1)
for some c>0 depending on the fixed data. This is uniform over radii in any compact subinterval of the indicated range. No minimization, stationarity or boundary regularity of E is assumed. This gives a second proof of the seed extension S49–50. It is not a proof of global minimality. This proof extends Geometry G2 by adding a tail estimate, a calibration defect, and a mixed-mode alignment on the noncompact product. No historical priority claim is intended.

**Setup and alignment.** It suffices to prove the estimate along arbitrary converging sequences, with the constants in the final lower bound independent of the sequence. Pass to a converging subsequence of radii in the allowed compact subinterval as needed. Write x=(rθ,z), θ∈S^{k−1}, z∈R^{n−k}, with probability measures dγ=f(r)dr dπ(θ,z), where f is the χ_k density, π the product of normalized sphere area and the standard free Gaussian; S⁰ has its two-point uniform measure. Let f₀=f(ρ)=P(K),
    λ=(k−1)/ρ−ρ,   a=1+(k−1)/ρ²,
    Λ=min(2k/ρ²,2) for k≥2,   Λ=2 for k=1.
The key strict inequality is a<Λ.

Rotate each comparison cylinder so its k-plane is the bottom k-dimensional eigenspace of ∫_E xxᵀdγ. In fact at the cylinder this matrix has eigenvalue γ(K)−ρ f₀/k on the k-plane, γ(K) on the free factor, by Gaussian integration by parts. By integrability its perturbation tends to zero when E tends in measure to the cylinder. Thus under the new alignment d=γ(E△K)→0 and
    ∫ (1_E−1_K) rθ_i z_j dγ=0
for all mixed coordinates. For k=n this step is vacuous. We prove a bound by a constant times this d².

**Radial calibration and tails.** Put τ=min(|r−ρ|,1) and Φ=τ². Choose a fixed small η>0 with a+2η<Λ and η<1/2. Take X=χ(r)(1−ηΦ)e_r, where e_r=(θ,0) and χ is a smooth [0,1] cutoff, one in a fixed neighborhood of ρ and supported in a fixed compact subinterval of r>0. Thus X is Lipschitz, div_γ X is bounded and
    div_γ X=λ−(a+2η)(r−ρ)+O((r−ρ)²)
near ρ. Set
    D=∫_{∂*E}(1−ν·X)dPγ,     G=∫_{E△K} τ dγ,     N=D+G.
Noncompact fields below may be cut off at infinity in the free coordinates and then passed to the limit by boundedness and finite perimeter. Gauss–Green and equal volumes yield
    P(E)−P(K)=D−(a+2η)G+O(∫_{E△K} Φ dγ).                          (51.2)
In fact div_γ X−λ has the stated first-order expansion on each side, and the error is bounded by a fixed multiple of Φ everywhere else.

The crucial tail estimate is
    ∫_{E△K} Φ dγ=o(N).                                            (51.3)
Indeed the BV product rule for Φ 1_{E△K} gives variation at most D/η+2G, since 1−ν·X≥ηΦ and Φ vanishes on ∂K. Each positive superlevel has measure ≤d, so ordinary Gaussian isoperimetry and weighted coarea bound this same variation below by
    inf_{0<s≤d} [I_HS(s)/s] ∫_{E△K} Φ dγ,
where I_HS is the ordinary half-space profile. The coefficient tends to infinity. In particular the defect outside any fixed ε-shell of ρ is o(N) as d→0. Constants in little-oh estimates may depend on fixed ε and η; first let d→0 at fixed parameters. Only sequences with P(E)−P(K)→0 need consideration, since ∫Φ1_{E△K}≤d in (51.2) and G≤d. On such sequences N→0.

**Signed radial displacement.** Take 0<ε<min(ρ/4,1/4) sufficiently small, and let 0≤ζ≤1 be a smooth radial cutoff, one for |r−ρ|≤ε and zero for |r−ρ|≥2ε. Define
    q(θ,z)=∫(1_E−1_K) ζ f dr,      Q=∫ q² dπ.
Then ‖q‖∞≤C ε, q(−θ,−z)=q(θ,z). By (51.3) and equal volume, ∫q=o(N). For the mixed modes, subtracting the exact alignment moment gives
    |∫ q θ_i z_j dπ|
       =|∫ (1_E−1_K)(ζ−r/ρ)θ_i z_j dγ|
       ≤ C_ε (∫_{E△K}Φ dγ)^{1/2} ‖(1+r)z_j‖_{L²(γ)}=o(√N),
since |ζ−r/ρ|≤C_ε τ(1+r).

We have
    G ≤ (1+O(ε)) Q/(2f₀)+C ε²D+o(N).                             (51.4)
Indeed on almost every ray at fixed θ,z the section in |r−ρ|<ε has finitely many jumps by BV slicing. If there is no upward jump it is an initial interval, including the full and empty possibilities. For its signed mass difference q₀ on that interval the integral of |r−ρ| over the defect there is ≤(1+C ε) q₀²/(2f₀), by f=f₀+O(ε). If there is an upward jump, the cost in G per ray is ≤C ε². The π-measure of those rays is ≤D/min_{|r−ρ|≤ε} f: the area formula for radial projection counts upward jumps with weight f and these have ν_r<0, where 1−ν·X≥|ν_r|. This yields the C ε²D term. Replacing q₀ by q in the squared integral and paying for the exterior of the shell costs o(N) by (51.3) and boundedness.

**Product Poisson estimate.** On the base let
    L=ρ^{−2}Δ_S+Δ_z−z·∇_z,       |∇_*ψ|²=ρ^{−2}|∇_Sψ|²+|∇_zψ|².
For S⁰ omit the angular differential operator and solve on each component. The component means then agree by symmetry. To avoid boundary traces of nonsmooth potentials, take q_t=e^{tL}q and solve −Lψ_t=q_t−∫q. Uniformly for t>0,
    ‖∇_*ψ_t‖∞≤C ε,     ∫|∇_*ψ_t|² dπ≤ Q/Λ+o(N).                  (51.5)
The spectral bound uses spherical harmonics of degree l and Hermites of degree p with l+p even, eigenvalue l(l+k−2)/ρ²+p. After the constant the mixed (1,1) modes have squared norm o(N) by alignment; all others have eigenvalue ≥Λ. For S⁰ the sign mode pairs only with odd p, with p=1 removed by alignment; the constant angular mode pairs with even p. The heat semigroup contracts each spectral subspace.

For the uniform gradient estimate integrate the product heat semigroup from t to infinity. The free-direction derivative on bounded functions is bounded by C e^{-s}/√(1−e^{-2s}) times the supremum norm at time s, by differentiating the Gaussian Mehler kernel. The sphere gradient bound is C/√s for s≤1 by the elementary heat Bochner inequality on the compact sphere of nonnegative Ricci curvature (alternatively apply the maximum principle to f_s²+2s|∇_* f_s|² for sphere heat alone). For s≥1 one has exponential decay by the sphere spectral gap and a fixed positive heat time from L² to C¹ on the compact sphere; subtract the sphere-component mean first. The other factor acts by a supremum contraction. These integrable bounds also give the usual smooth semigroup potential for t>0; the function itself may be centered in L². In particular no unbounded mixed projection is subtracted from the bounded source in the supremum estimate.

**Tangential cost.** Write
    Z_t=−ζ(r)((r/ρ²)∇_S ψ_t, ∇_z ψ_t).
This field is tangential to the radial coordinate and div_γ Z_t=ζ(q_t−∫q). Its flux on the cylinder vanishes. Thus
    ∫_{∂*E} ν·Z_t dPγ=∫ q(q_t−∫q)dπ.
Since 1−ν_r²≤2(1−ν·X), Cauchy bounds the square of the left side by 2D∫_{∂*E}|Z_t|². Uniformly in t,
    ∫_{∂*E}|Z_t|² ≤ (f₀+C ε) Q/Λ+C ε² D+o(N).                    (51.6)
To see this, first bound |Z_t|² by (1+C ε)ζ²|∇_*ψ_t|². In the resulting boundary integral insert the signed factor ν_r at cost ≤C ε²D by 1−ν_r≤2(1−ν·X) and (51.5). The signed integral is precisely the flux of ζ²|∇_*ψ_t|² e_r. Relative to the cylinder it changes by the integral against 1_E−1_K of
    [(ζ²)′+((k−1)/r−r)ζ²]|∇_*ψ_t|².
The inner ε-shell costs ≤C ε∫|∇_*ψ_t|² dπ by radial thickness, and the transition region, with fixed ε, costs o(N) by (51.3). The reference flux is f₀∫|∇_*ψ_t|²dπ. This proves (51.6).

Pass to t↓0 in the scalar pairing using L² convergence. It follows that
    Q ≤ [2f₀/Λ+O(ε)]D+o(N)
by the positive root of the quadratic inequality in Q (the squared mean is o(N)). Insert this into (51.4) and obtain G≤[1/Λ+O(ε)]D+o(N). In (51.2), choosing ε small after fixing η now gives P(E)−P(K)≥c₁N for small d, by the strict spectral gap. Finally G≥c₂ d², since γ{τ≤s}≤Cs for small s and we may put s=d/(2C). This proves (51.1).

**Limitations.** Constants here need not be uniform in dimension, at zero pressure, or at a marginal degree-two eigenvalue. Inactive even free modes are harmless only after the mixed rotations have been removed. No classification of remote competitors and no equality at a rank switch follow from this local estimate alone.


Audit: the weighted coarea tail, radial jumps, mixed rotation projection, bounded product heat potential, signed radial flux and strict spectral margin received a separate proof-level cold read. This is a local quadratic estimate modulo rotations, not a global comparison or a historical priority claim.

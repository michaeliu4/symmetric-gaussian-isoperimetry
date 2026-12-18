# T111. Signed normal width dispatch at adjacent late contacts

**Internal audit and scope.** Geometry independently cold-read the conditional width argument. The coordinator checked the paired first-width normalization, the small-displacement quadratic product term with an explicit bounded-curvature truncation, cancellation of the separately optimized leading terms, and the strict ordinary Gaussian dilation margin in the radial regime. The first-width dependency is [Ramírez Luna, Theorem 1.3](https://arxiv.org/pdf/1902.08221), not projective *isoperimetric* classification. The [T110 curvature bootstrap](T110-ANGULAR-FRAME-SIGNED-CURVATURE-BOOTSTRAP.md) was independently cold-read by Rank as well. With the inherited T31–40 sweepout/regularity and G24 conformal inputs, this is a non-effective exclusion of adjacent late *nonconvex* contacts, not a new all-mass prescribed profile.

## T111. Signed normal width dispatch at all adjacent late contacts

**Claim.** Under the inputs of T107 and T110 there is no sequence of adjacent nonconvex contacts as k→∞. This proof uses T110 A–B for s→1, the pressure and rank scales (107.2), Geometry G24's paired projective **first widths**, and the Gaussian width recovery T35–40. It does not require a full projective isoperimetric classification, T107's nonlinear radial map, or T108–109. T110 with the following steps is a single proof; T110 A–B alone does not include width.

Write d=k, n=N=d+1, h=d^{-1/2}. We have Gaussian perimeter P, signed orientation H=u+b, U=Eu>0, E u²≤(3U²+bU)/2, E t=d−bU, U²≤d−bU, 0<b≤b_k(mass), b_k(mass)√d→1 and log(C_N/P)=b_k(mass)²/4+o(d^{-2}) with C_N=ρ_N(√d). The strict positive scale b√d≥1/4 of T107 can be assumed; alternatively the first argument below directly forces b√d→1. The capacity, nearest-point and regular-locus hypotheses are as in T31–40 and G24. In particular the projection to the regular nearest foot is only used where a tangent ball exists.

### A. The normal sweep keeps its quadratic curvature term

Use exactly G24's two glued conformal lifts, **without a central dilation**, and the signed distance sweep in both directions. For clarity, on the sphere of radius √(2n) in 2n dimensions write points as √(2n)(sin φ ξ, cos φ η) with ξ,η on the two unit (n−1)-spheres. We lift E by ξ=x/|x|, z=log(|x|/√d), and tan(φ/2)=exp(±z−arsinh(1)) in a small fixed core |z|<δ. Outside |z|>2δ use log sin(2φ)=f(z)=z+(1−e^{2z})/2, interpolating log sin(2φ) between as in G24. Let J_* be probability area at φ=π/4 and D=J_*/C_N.

By Ramírez Luna, arXiv:1902.08221, Theorem 1.3, the first width of RP^{2n−1} is the least minimal Clifford area, here attained at this balanced split by the midpoint convexity argument of G24. We use just that width statement. Probability normalization on the covering sphere and projective quotient agree, with area rescaled by the radius factor. Each lift separately sweeps empty to full in the projective quotient, as in T31 and G24 (L¹ continuity, no concentration, fundamental-class filling). Thus each normalized supremum of the lifted areas divided by DP must be at least C_N/P.

Put X=(t−d)/√(2d), V=hu, p=u²/t, β=b√d. Extract limits for β and the moments below. By (24.2), X has uniformly bounded polynomial moments of any fixed order and the needed exponential tail control. In the limiting law V²=p since t/d→1. The radial identities from G24 give, for j≥2,

    E X^j=(j−1) E[(1−p)(t/d)X^{j−2}]−hβ E[VX^{j−1}]/√2.

No sign assumption on the limiting V is needed. The signed normal sweep displacement is denoted by τ (not the curvature norm s). With r'=|x+τν| and T'=r'²/d, G24 (24.4) bounds the relative area by integrating

    exp(bτ−τ²/2) ∏ ψ(τ κ_i) · K_±(T'),    ψ(z)=(1+z)_+e^{-z},

in the conformal core, with K the lift factor. Only τ=h L with uniformly bounded L is needed to compute each supremum to error o(h²). This is exactly G24's uniform tail and localization argument: outside displacements O(δ√d) Gaussian damping absorbs the glued upper factor O((1+T')exp(Cδ³d)), and inside these displacements radial concentration removes the complement of the core. There the logarithmic error is O(h(|X|+|τ|+1)³), dominated after truncation by a small multiple of X²+τ². At bounded τ, dropping the product gives a ratio at most e^{−τ²/2}(1+h η_± E X³+O(h|τ|+h²)); the τ=0 area equals 1+h η_± E X³+O(h²). These arguments require bounded β but not β≤1/3 or mass exactly 1/2.

The improvement over (24.6) with C=0 is to retain the full curvature damping. By T110, q→1 in probability. Restrict to |X|≤R and 1−ε≤q≤1+ε. On this subset all |κ_i| are bounded, and

    ∏ ψ(τκ_i)=1−h²L² q/2+O(h³)

uniformly in bounded L, by Σ|κ_i|³≤q^{3/2}. The lift factor tends uniformly to one there. Elsewhere the product is ≤1. Sending R→∞ and ε↓0 after the limit gives a loss of at least h² L²/2+o(h²), in place of just the Jensen loss h² L² E p/2.

Explicitly let η_±=(2√2/3∓1)/4, a_±=−3η_±/√2−1/32 and ζ_±=3√2η_±. The core lift expansion (24.5) at the original point is
1+hη_± X³+h²(a_± X⁴+η_±² X⁶/2)+O(h³)
in expectation. The displaced X becomes X+√2 h LV+O(h³) and therefore contributes h² ζ_± L E[V X²]. Set Z=lim E[V X²] and D_±=lim E[a_± X⁴+η_±² X⁶/2]. The preceding improvement bounds each supremum by

    1+hη_± E X³+h²[D_±+(β+ζ_± Z)²/4]+o(h²),

maximizing L(β+ζ_± Z)−L² for each sign independently; β in this formula is its subsequential limit.

Average the two upper bounds with ω_±=(1±2√2/3)/2. The linear terms cancel exactly, including without a rate for E X³. We have averaged η²=1/144, ζ²=1/8. By the j=6 identity the averaged coefficient of h² is

    β²/4 − (lim E[pX⁴]−Z²)/32 − lim E[(1−p)X⁴]/72.

The middle parenthesis is nonnegative by Cauchy. The necessary lower bound C_N/P=1+h²/4+o(h²) and β≤1 force β=1 and lim E[(1−p)X⁴]=0. Thus lim E X⁶=0, and then the j=2 identity gives E p→1. In particular E u²/d→1 and E(d−t)²=o(d). Centered dilation now forces U/√d≥√(2/3)−o(1), much more than the U≫d^{1/6} threshold already sufficient in T107.

### B. Ending the near-radial case with ordinary dilations

For a short alternative to the nonlinear ascent of T107, use exactly T35–40's ordinary inward sweep, dilations e^a with 0≤a≤a₀=b/U, and final outward sweep from e^{a₀}E. Here a₀ is comparable with d^{-1}. The inward sweep costs at most P. Write z=d−t and

    ψ_v=exp(dv−(e^{2v}−1)t/2),  f=∫₀ᵃ ψ_v dv,  G=∫₀ᵃ(e^{2v}−1)ψ_v dv.

Stationarity applied to f gives the exact relative dilation cost
1+E[b u f−u²G]
as in Rank R34 (34.1) for constant θ. For 0≤a≤a₀/10 this is ≤1+b²/10+o(b²) since f=a(1+o(1)) on |z|≤√d log d and the errors in its mean against u are o(a√d). On a₀/10≤a≤a₀ complete the square. Uniformly there

    E(f²/G) = 1+(bU−2)a/3−d a²/6+o(d^{-1}).

Indeed on that core, f/a=1+za/2+(z²/2−t)a²/3+O((1+log d)^3 d^{-3/2}), while G/a²=1+2(z+1)a/3+(z²+2z−2t+4/3)a²/4+O((1+log d)^3 d^{-3/2}). In the quotient the t coefficient is −1/6; remaining second-order terms in 1,z,z² are negligible in mean since E z=bU and E z²=o(d). Outside the core f²/G≤exp(C(1+t/d)) follows by bounding ψ_v and its reciprocal for v=O(1/d); radial concentration absorbs this to arbitrary inverse power. As bU≤1+o(1), the relative cost is at most 1+b²/4−c/d² for an absolute c>0 throughout that range. This lies strictly below C_N/P by (107.2), since exp(x)≥1+x and b≤b_k(mass).

At the endpoint dilation itself the initial area ratio is ≤1+b a₀ U−a₀² E u²+o(b²)≤1+o(b²). For the outward sweep use the final paragraph of T107 with H₀=e^{2a₀}−1=O(1/d). The tilt changes the mean support to (1+o(1))U, so for 0≤τ≤√(H₀d+2) the relative cost cannot exceed the endpoint ratio; beyond it the direct completed-square estimate is <1. Hence the whole even sweep has supremum strictly below C_N, contrary to the fixed Gaussian width.

This proves the stated nonconvex adjacent-contact exclusion, asymptotically and conditional on the quoted width and regularity inputs. No pressure envelope for all ranks follows solely from this argument.

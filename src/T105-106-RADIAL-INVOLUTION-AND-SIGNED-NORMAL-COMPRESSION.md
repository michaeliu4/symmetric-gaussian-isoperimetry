# T105–106. Two geometric transformations for signed curvature tails

## T105. An angular radial involution and a one-sided signed estimate

**Exploratory only.** Let N≥3, d=N−1, r=|x|, t=r², and suppose for clarity that the stationary centrally symmetric boundary of E is smooth and compact away from the origin, H=u+b, b>0. The involution x↦sx/r, s=F_N^{-1}(1−F_N(r)), preserves Gaussian measure and antipodal symmetry. Let ρ=ρ_N, g=r/s, ξ=ρ(s)/ρ(r), η=(ξ²−g²)/(2tg). By the weighted area formula the perimeter ratio of the transformed set to the original is

    E √(g²+(ξ²−g²)u²/t) ≤ 1 + E[g−1+ηu²] .

Indeed |ds/dr|=1/ξ and the tangential stretch is 1/g; in Gaussian volume the Jacobian is one, so on normals the inverse transpose gives the norm displayed. A cone u=0 would be invariant. Correspondingly E_{χ_d} g=1 by r↔s. Define

    f(t)=−[∫₀ʳ ρ(z)/z dz −∫ₛ^∞ ρ(z)/z dz]/ρ(r) < 0.

The two integrated masses against ρ are equal before weighting by 1/z, and truncation to the lower quantiles is strictly more effective than truncation to the upper ones, proving the sign even when the intervals overlap. Differentiation gives 2t f′+(d−t)f=g−1. Since divγ X=d−t−bu and ∇t=2X, the last excess is exactly

    E[(2 f′+η)u² + b f u].                                           (105.1)

Thus minimality forces (105.1) nonnegative. This radial estimate is sensitive to the sign of u. Its quadratic coefficient need not be negative (at r↓0, η behaves like a positive multiple of 1/(rs) times a logarithmic correction). To make the last assertion precise, χ-tail comparison gives ξ~ rs/N as r↓0, whence η~ s³/(2N²r); and f=−1/d+g/N+o(g), so f′ has order 1/(rs) and cannot offset η. This also shows why the sign alone does not settle nonconvex fixed-dimensional contacts. Extending the action estimate and IBP to noncompact or singular surfaces additionally requires tail control before use. No classification by this estimate is claimed.

**Extension for actual minimizers.** For N≥3 the upper estimate and (105.1) are valid for the S4 class as well. At infinity, Mills estimates by a single integration by parts and F_N(s)~sρ(s)/N give s=Θ((ρ(r)/r)^{1/N}), ξ=Θ(1/(rs)), g=O(poly(r)e^{t/(2N)}). The integral formula, rewritten using complementary end intervals, gives |f|=O(1/(rs)), and the ODE then yields the same polynomial times exponential bound for f′. At zero use the preceding asymptotics and |u|≤r, so the terms are bounded there. The Gaussian weighted perimeter of the original minimizer on shells has polynomial times e^{−r²/2} decay: for any R compare E against E∩B_R corrected in a fixed compact pair of balls away from the origin, where an odd flow with nonzero first volume derivative exists. The cost is at most ρ(R)+O(γ(ℝᴺ∖B_R)) for a.e. large R. Thus all terms and ordinary inner/outer cutoff errors against X are integrable or vanish, and the radial divergence holds distributionally by the ambient first variation applied to cutoff multiples of x. The area formula applies on annuli to the reduced boundary; the transform stays globally BV because the integrals are finite, with the isolated origin removable at zero area cost by an elementary ball cutoff. The earlier parenthetical on η meant only an obstruction; the precise leading order at zero is s³/(2N² r), not 1/(rs) without the extra logarithmic factor. This extends the transfer but does not resolve its signed upper bound.

## T106. Two-node signed Gaussian-normal compression

Fix d real principal curvatures κ_i, H=Σκ_i, q=Σκ_i², p₃=Σκ_i³, p₄=Σκ_i⁴, and D=d q−H². If D=0 use the sole common node H/d. Otherwise put

    l=(d p₃−Hq)/D,   m=(q²−H p₃)/D,
    P(z)=z²−l z−m,   r_±=(l±√(l²+4m))/2,
    d_+=(H−d r_-)/(r_+−r_-),    d_−=d−d_+.

Then for every real t, with ψ(z)=(1+z)₊e^(−z),

    ∏ ψ(tκ_i) ≤ ψ(t r_+)^{d_+} ψ(t r_−)^{d_−}.                        (106.1)

There are no sign constraints on the nodes or curvatures. The masses need not be integral. In the common positive range and t≠0, equality holds exactly when there are at most two distinct curvatures. More precisely, M=max_i(1+tκ_i)>0 and log of the right side minus log of the left side is at least

    t⁴/(4M⁴) · [p₄−p₃²/q−(q²−Hp₃)²/(qD)].                             (106.2)

Proof. The polynomial P is orthogonal to constants and z under the empirical sum. If there are two support points they are its roots; if more, P must change sign twice inside their convex hull (else multiply by a degree ≤1 sign-corrector to contradict orthogonality). Its roots are distinct, bracketing H/d since P(H/d)=−D/d²<0. Thus the masses are positive. Polynomial division by P proves exactness of the replacement Σ f(κ_i)→Σ d_± f(r_±) through degree three. On the positive interval f(z)=log(1+tz)−tz has fourth derivative −6t⁴/(1+tz)⁴. The cubic Hermite interpolant at r₊,r₋ therefore majorizes f with pointwise error ≥t⁴P(z)²/(4M⁴). Sum and use ΣP(κ_i)²=p₄−l p₃−m q, obtaining both assertions. If a focal factor already vanishes on the left, (106.1) is immediate.

**One pressure parameter.** At fixed d,H,q let Z(t)=ψ(t r_+)^{d_+} ψ(t r_−)^{d_−}, L(t)=1+l t−m t². Within its positive interval,

    −(log Z)'=t(q−mHt)/L(t),   ∂_{p₃} log Z=∫₀ᵗ s²/L(s)² ds.

The first is direct rational combination of the two nodes, the second by differentiating the first and using d m+H l=q. This derivative is increasing in t. For jump-tilted normal comparisons at multiplier λ the compressed density W=e^(λt−t²/2) Z obeys

    L W'=[λ+(λl−1−q)t+((H−λ)m−l)t²+m t³] W.

These pointwise comparisons may be integrated in normal coordinates up to the cut locus and then with the positive kernels extended to their focal intervals. They retain the empirical trace as well as the cubic dispersion. They do not by themselves bound either integral after averaging over surface points with varying H and q; in particular optimizing a signed skew parameter is still necessary. They are not a comparison theorem for the full profile.

**Internal check:** the coordinator checked the involution area Jacobian and scalar drift (which are not uniformly of favorable sign), and the two-node orthogonality, signed Hermite remainder, and skew-gradient identity. These do not solve the remaining nonconvex fixed-ambient comparison. The signed quadrature comparison is independent of the discrete-rank interpolation [R116](R116-DISCRETE-SHAPE-CHORD-FOR-NORMAL-JACOBIANS.md).

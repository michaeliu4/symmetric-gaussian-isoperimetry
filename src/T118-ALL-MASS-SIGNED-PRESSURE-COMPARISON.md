# T118. An all-mass signed pressure gap in arbitrary ambient growth

**Scoped theorem (Transport + Rank).** Take the regularity, stationarity and ordinary even volume-stability assumptions of T114, with d→∞, no convexity assumption, H=u+b, U=Eu≥0, and b>0 tending to zero with no rate constraint. Write δ=γ(chamber)−1/2 with either sign. Use the ambient-rank convention

    C_j(b)=ρ_j(R_j(b))+b(F_j(R_j(b))−1/2),   R_j(b)−(j−1)/R_j(b)=b
    C=min_{2≤j≤d+1} C_j(b).

Then eventually

    P−bδ > C.                                                  (118.1)

The assertion is sequential and non-effective in d and b. It does not assert this strict inequality at b=0: the sphere of radius √d is sharp there. The pressure sign and U condition are essential. We use T117 for the stationary projection step and R127 for the clipped commutator in one regime.

## A. The pressure-only localization

Suppose instead P−bδ≤C along a sequence. Put h=1/√d, λ=max(h,b), c=1/√π. By taking j−1=⌊λ^{-2}⌋ and writing x=(j−1)^{-1/2}=λ+o(λ), the elementary peak expansion gives

    C ≤ c [1+b²/6+(λ−b)²/12+o(λ²)].

Indeed R_j=√(j−1)+b/2+o(λ), so the density is c[1+x²/12−b²/4+o(λ²)] and F_j(R_j)−1/2=c(b/2−x/6)+o(λ). Thus limsup P≤c. T117 and T114 §§2–5 through (9) apply with this λ and arbitrary δ: T117 gives the mass and planar exclusion in place of half mass, and the scalar test (3) gives

    EY≥(c+bδ)/P≥(c+bδ)/(C+bδ) ≥ 1−b²/6−(λ−b)²/12+o(λ²).

Here first Y uses the tilt constant c, as in T114. The denominator is positive since C+bδ≥P and the tube comparison bounds P below. In particular EY≥1−o(1), as needed for Z→0. Thus, setting B=|X|+V+Z+λ² as in T114, the same subtraction as (11) gives

    .005 V + c₀ E[D₀/(1+N)] + E[q(z+2ba+b²)]/3
                       ≤ (λ−b)²/3+o(B).                        (118.2)

As in T115, B=O(λ²); use the last square to bound Z and (8)–(9) for X. Since z≥h² wherever s>0, z+2ba+b²≥(h−b)_+²=(λ−b)². We obtain

    V+E[D₀/(1+N)]=o(λ²),
    E q[(√z−b)²−(h−b)_+²+2b(√z+a)] = o(λ²).                   (118.3)

If b/λ is bounded below by a positive constant, (118.3) gives E q(z+2λ a+λ²)=o(λ²) by T115's argument. The signed clipping and polarization in T114 §§6–7 (spectral λ, actual b) then contradict U≥0. We may therefore assume b=o(h), λ=h. At this scale (118.3) gives only

    E q(z−h²)=o(h²).

Indeed (√z−b)²−(h−b)²≥(1−b/h)(z−h²), but 2b(√z+a) cannot yet fix the signs. A relative argument is needed.

## B. Choosing the sign below the ambient scale

All hypotheses of R127 follow. Explicitly V=o(h²), X=O(h²) and E|q−1|M=o(h^{3/2}) by T114 §5, the last using the centered estimate in (6) and Cauchy on the negative part. For s≤2,

    E[‖A²−h² I_tan‖²;s≤2]=E[q²(z−h²)+h²(q−1)²;s≤2]=o(h²).

In particular E[tr A⁴;s≤2]=O(h²). These are enough for (13)–(14) of T114 with λ=h: the signed square (12) is not needed there. The clipped tensor B₁ has intrinsic derivative energy o(h²), ambient derivative energy O(h²) and squared L² distance to A of order o(h²). Its commutator in R127 now gives

    hU→1,     E s³ a=h+o(h).

Recall the crucial contraction: the averaged Gauss commutator of B₁ with itself gives E[H tr(A B₁²)−(tr A B₁)²]=o(1). One drift error pairs div B₁ with B₁x, not with the product of their separate norms |B₁||x|. The bound E|B₁x|²=O(1) follows by even stability on the ambient B₁, bounded coordinate covariance and the radial tail, as in R127. This yields h² E H²→1, and the dilation test fixes the sign of the mean. No fourth-moment tail assumption is used.

## C. Resolving curvature and support at the smaller scale bh

Use p=u/U, m=Es, w=s−m p, K₀=|∇A|²−|∇s|². Write Q_c(f)=Q(f−(Ef)p). As in R127 the support-centered test of s gives

    E K₀+2E w²+Q_c(s)=b(m²/U−E s³a)=o(bh).                    (118.4)

In the regular-part setting Q_c(s) and mixed terms can be read as limits along common capacity cutoffs of s, as in T114; the Simons formula gives the displayed integrated bound and nonnegative terms. No separate finite E q² is presumed. In particular E w² and E K₀ are o(bh).

Here is a signed version of T41's support estimate. The function g=h(|H|−s) satisfies |∇g|≤C√K₀ a.e. In fact the trace of ∇A−(A/s)⊗∇s costs at most √(d K₀), while ||H|−s|≤2√d √(q−κ_*²) with κ_* of largest absolute value (separate this term from the signed sum). Use signed Codazzi from T110B and the zero-level derivative rule. Therefore E(1+q)(g−Eg)²=o(bh) by stability and cutoffs. Moreover

    h(|H|−H)≤2h |u| 1_{H<0} ≤ C |w|,

since u=H−b, m→1 and hU→1. Consequently Var p≤o(bh)+C h² Var s. Together with w this gives

    Var s+Var p=o(bh).                                        (118.5)

Set D=1−Eq+b/U=E(q−m²)(p−1), Y₃=Es³−m³=E(s−m)²(s+2m). The centered dilation test gives 0≤Q_c(1)=D−2Var p≤D. For the covariance upper bound split hH=g+h s+h(H−|H|). The centered g term costs o(bh) using E[(q−m²)²/(1+q)]≤C Var s. In the last term, use the centered covariance against q−Eq: the part q≥Eq is favorable; the negative part satisfies (Eq−q)_+≤2m|s−m|+Var s and is handled by Cauchy with (118.4)–(118.5). The middle term costs at most hY₃. Hence

    D≤o(bh)+C hY₃.

On the other hand

    Q_c(s,1)=m(1+b/U)−E s³+2E[w(p−1)].

Its modulus is at most √(D Q_c(s)) by polarization. Since 1+b/U−m²=D+Var s, we conclude Y₃≤C D+o(bh). Absorb the h term, proving

    D+Y₃=o(bh),      m=1+bh/2+o(bh).                          (118.6)

All uses of h|H| and p as tests are energy-admissible by E(1+|x|²)q<∞ and the stability/Fatou estimate. For g alone, which is bounded by 2s, use the q-capacity exhaustion. The covariance terms themselves are integrable by Es³<∞ and h|H|≤s.

## D. A global supporting line at the ambient spectral square

Switch the normal test constant now to C_+=C_{d+1}(b), not c. Write Y_α(s,b;C_+) for the scalar factor of T114 §3 with this replacement, and Y^+ for its weighted sum. Then

    E Y^+ ≥ (C_++bδ)/P ≥ 1.                                  (118.7)

Consider s sufficiently near 1. At p∈[0,1] define

    F(p)=[Y_{√p}(s,b;C_+)+Y_{−√p}(s,b;C_+)]/2.

The function pF(p) has a supporting upper tangent at p=h² valid on the whole interval for all late indices. Indeed, near p=0 the even part is C² with uniform derivatives by the smooth small-parameter scalar integral of R124 (through four α derivatives). At s=1,b=0,C_+=c its first derivative F′(0) is −1/12 by (4) of T114. Thus (pF(p))″ is strictly negative on a fixed small interval, uniformly for nearby parameters. Outside that interval use the strict uniform gap F(p)<F(0) at the limiting parameters by the χ-peak bound, compactness and continuity. The tangent at h² tends to pF(0), giving the global assertion. Summing over p_i=α_i² uses ∑p_i=1=d h² and gives

    Σ p_i F(p_i) ≤ F(h²).

The odd part O(α)=(Y_α−Y_{−α})/2 is O(b) uniformly for all α∈[−1,1], by reflection and differentiation in b at fixed C_+. Its α derivative is O(b) on a fixed neighborhood of zero by the same smoothness and the vanishing at b=0. Consequently |O(α)−O(h)|≤C b|α−h| for all α (outside that neighborhood the separation is bounded below). On s near 1,

    E[Σ p_i(α_i−h)²; s near 1]=o(h²).

This follows by Cauchy from E[‖A²−h² I_tan‖²;s≤2]=o(h²), hH→1 in L² and s→1 in L²: on any fixed neighborhood bounded away from zero these give E[(a−h)²;s near 1]=o(h²) by contracting A²−h² I against A. Also E[(z−h²);s near 1]=o(h²). Thus replacing the odd part by O(h) in the upper bound costs o(bh). The excluded event |s−1|≥ε has probability and q-mass o_ε(bh) by (118.5)–(118.6); the factors are uniformly bounded. Write s_+ for the positive solution of s_+²−b h s_+=1, so s_+=1+bh/2+o(bh). Taylor of Y_h around s_+ with bounded second derivative, (118.5) and (118.6) give

    E Y^+ ≤ Y_h(s_+,b;C_+) + o(bh).                           (118.8)

Finally the exact positive sphere with H−u=b has radius R_{d+1}(−b) and curvature norm s_+. Its scalar test equals 1 with coefficient C_−=C_{d+1}(−b), by the exact nearest-foot formula. But

    C_+−C_− = ∫_{−b}^b [F_{d+1}(R_{d+1}(t))−1/2] dt
            = −bh/(3√π)+o(bh),

since b=o(h) and the χ mass at its mode is 1/2−h/(6√π)+o(h), uniformly to this order over the integration interval. The scalar factor is affine in this coefficient with derivative tending to √π. Hence Y_h(s_+,b;C_+)=1−bh/3+o(bh), contradicting (118.7)–(118.8). This proves (118.1).

**Interpretation.** This is the problematic signed orientation only. It supplies a pressure comparison at every mass without a planar classification input and without assuming an ambient spare coordinate, but still at sufficiently small positive pressure and high dimensions. Larger finite pressures and the unrestricted sharp profile are not settled here.

**Quantitative corollary, with non-effective absolute constants.** Under these assumptions, for all sufficiently large d and sufficiently small b>0 the gap is at least c₁ b max(d⁻¹ᐟ²,b). To see it, negate the existence of such a bound along d→∞, b→0 and assume upper excess o(b max(d⁻¹ᐟ²,b)). When b/max(d⁻¹ᐟ²,b) stays positive, this changes the §A comparison by o(λ²) only. When b=o(h), (118.7) is changed to E Y⁺≥1−o(bh), still contradictory to (118.8). This does not give a usable cutoff for any moderate b.

**Internal review.** Rank, Variations and the coordinator independently read the signed argument, including curvature commutator input, defect terms at scale bh, global supporting line in the squared eigenvalue, and the sign of C₊−C₋. No historical priority or external verification is claimed.

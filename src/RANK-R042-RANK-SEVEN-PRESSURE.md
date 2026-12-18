# Rank-seven center lower bound from a fractional-rank obstacle

Uses [the inward front dilation test](R047-DILATED-INWARD-FRONTS.md), independently read conditional on the phase-field width chain, and the [prior lower curve](R044-046-REFINED-PRESSURE-OBSTACLE.md). Result does not supply the exact rank-seven profile.

## R42. A nonintegral pressure obstacle excludes rank seven at the dimension-free center

Conditional on the pressure-width chain in Reflections R35–47, especially R47's dilation at immersed fronts. This is an independent estimate not using projective isoperimetry. I obtain
    I₇(1/2) > .56435 > 1/√π.
Thus a putative dimension-free half minimizer cannot depend on just seven Gaussian coordinates. No all-ranks conclusion follows.

Use the notation of Reflections R44 except that m_p=1−F_p(R_p(μ)) is the exterior mass; R_p(s)=(s+√(s²+4(p−1)))/2. Put p=9/4, a=√(5/8), C=ρ₇(√6)/ρ_p(√(p−1)), B=Cρ_p(2a)exp((a²−1)/3), J=B/ρ₇(2). Define

    G(μ)=Cρ_p(R_p(μ))                 for 0≤μ≤a,
         B exp((1−μ²)/3)             for a≤μ≤1,
         Jρ₇(R₇(−μ))                 for 1≤μ≤τ,
         ρ₁(μ)                        for μ≥τ,

where τ solves the matching equation Jρ₇(R₇(−τ))=ρ₁(τ) and lies in (1.22051,1.22054). In fact R_p(a)=2a and R₇(−1)=2. On the first three pieces −(log G)′/μ equals in order
    α_p=1/(2−μ/R_p),         2/3,           (1−μ/√(μ²+24))/2 .
The first two agree at a, and the third is exactly the improved α from Reflections R47, in ambient dimension seven.

Let L(μ)=μ/2+μ∫_μ^∞G(s) ds/s², L(0)=G(0)=W₇(0), and m₀=.5−L′. As always L−μL′=G and m₀′=G′/μ. Then L≤min(B₁,B₂), with B_j the pressure branches of R35. Indeed G≤ρ₁ by logarithmic differentiation up to τ; on μ≤1.1 the ratio G/ρ₂(R₂) is increasing because α₂≥α_p and α₂≥2/3 for μ≥a. At 1.1 the numerator is <.400 and denominator >.404. For μ≥1.1 use B₁≤B₂ as in Reflections R42, and integrate backwards for the comparison below 1.1.

Now W₇≥L by the minimum-ratio argument of Reflections R44. To spell this out, suppose c=min (W₇−μ/2)/(L−μ/2)<1. The ratio is positive, one at zero and eventually one by the older slab interval. For μ≥a, in the coordinates x of Reflections R40 with α=2/3 up to 1 and α=(1−μ/√(μ²+24))/2 afterwards, W₇/μ−.5 is concave where W₇<min(B₁,B₂) by Reflections R47, whereas L/μ−.5 is convex throughout this range (linear up to τ). An interior zero of the nonnegative difference after multiplying the latter by c would force zero up to a larger-pressure obstacle endpoint, impossible since c<1. Thus minimum occurs at 0<μ≤a. Here the C² lower test μ/2+c(L−μ/2) gives P=cG, m=c m₀, and P/ψ″=2−μ/R_p<2. The convex comparison of Reflections R44 forces
    m/P≥m_p/ρ_p(R_p).
However on this first arc m₀=C m_p +D, where

    D=1−F₁(τ)+J[F₇(2)−F₇(R₇(−τ))]
        +B exp(1/3)√(π/3)[F₁(√(2/3))−F₁(a√(2/3))]−C[1−F_p(2a)]
      ∈(−.000121,−.000098).

Its strict negative sign contradicts the comparison. Finally m₀(0)>.56 and m₀(.225)<.5, so the strictly convex L has its minimum in (0,.225) and its minimum value there is G(μ)≥G(.225)>.56435. The pressure identity at a half minimizer in Reflections R38 yields the claim.

**Elementary arithmetic bounds.** The following enclosures suffice; the decimal endpoints are rational. Use 3.1415926<π<3.1415927. The logarithmic Stirling bound (through 1/(12x)−1/(360x³), next error between zero and 1/(1260x⁵)) at x=81/8 and the nine-step gamma recurrence give .94174269<Γ(9/8)<.94174271. For the remaining quantities one may use the exponential Taylor series through degree 28 (error ≤e⁴ 4²⁹/29! for |x|≤4), roots by raising to integer powers, and
    F_k(r)=z^{k/2} exp(−z)/Γ(1+k/2) ∑_{j≥0} z^j /[(k/2+1)…(k/2+j)],    z=r²/2 ,
retaining through j=20 and bounding the remaining positive tail geometrically with ratio ≤2/21 since all required z≤2. For logarithms use 2∑_{j=0}^{14} y^{2j+1}/(2j+1), |error|≤2|y|³¹/[31(1−y²)], y=(x−1)/(x+1), after factoring powers of two to 1≤x≤2. This gives

    .954652<C<.954654,       .416717<B<.416719,      .90448<J<.90449,
    .59514<B exp(1/3)√(π/3)<.59515,    .318698<C[1−F_p(2a)]<.318699,
    .585783<F₁(√(2/3))<.585784,        .481394<F₁(a√(2/3))<.481395,
    .220222<F₇(2)<.220223,             .49993<C[1−F_p(R_p(.225))]<.49994,
    .564357<G(.225)<.564360,           .56720<C[1−F_p(R_p(0))]<.56722.
At 1.22051 and 1.22054 respectively the difference Jρ₇(R₇(−μ))−ρ₁(μ) is in (−.000004,−.000003) and (.000004,.000006). Use the defining expression for J rather than a prematurely rounded value. Monotonicity then gives .777728<F₁(τ)<.777740 and .182412<F₇(R₇(−τ))<.182418. Only scalar elementary estimates, not a search over bodies, are used.

**R42 precision clarification.** For the narrow Γ(9/8) line use 3.14159265358<π<3.14159265360 (e.g. the alternating arctangent series in Machin's formula through degree 19), retaining extra digits prior to the displayed final roundings. The coarser π line is sufficient for the other scalar estimates.

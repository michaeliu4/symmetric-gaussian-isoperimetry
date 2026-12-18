# T64. Logarithmic curvature bridge; larger opening and an integrated replacement

Use the same compact, smooth, centrally symmetric strictly convex stationary and evenly stable setting as in T63, with b>0. Keep q=s², a=tr A³/s³, K₀=|∇A|²−|∇s|². **Either** of the following hypotheses suffices for
    P+b(γ(K)−1/2)>1/√π :
  A. κ_max/s≤.16 everywhere, without an independent pressure bound;
  B. b≤.08 and E[K₀/q]≥1.86 E|∇log s|², without any pointwise curvature bound.
The ingredients of the proof are exact; neither restriction is asserted for an arbitrary compact winner.

**Scalar estimate.** With Y the AM–GM average of T63, in either regime one has
    Y−1≤ (1−q)/4 +.45(s−1)²−.267 b a s.                     (64.1)
The low side s≤1 is immediate from Variations V33, since 2√(.067·.22)+.025>.267. In A, d≥40 and Rank R27 gives b≤.32. (The weaker d≥39 would also suffice.) For the high side s≥1 write v=s−1. Use the T63 high-side factor bound whenever (α,b) lies in either rectangle
    [0,.16]×[0,.32]   or   [0,.277]×[0,.08] .
Here α=κ_i/s. The same proof and table work: in the starting estimate for y=α²≤.277² one has 1/12−y²/[6(1+y)]>.0824, so 1−Z_α(1)≥.082 y by the quadratic exponential bound. In the T63 residual, the constant coefficient is nonnegative by grouping α²(.052−.462 b²), b²(.052−.454 b²), αb(.284−.264α²−.512b²). Direct bounds on negative terms in degrees 1–3 give respectively at least .27, −.45, .63 in both rectangles. Higher terms are nonnegative and .27−.45v+.63v²>0. This propagates the same factor inequality.

For each of these factors, after moving .267 b α s to the left, the remaining contact saving is
    .082α²+.227b²−.238αb ≥ .054b²
and the adverse slope cost is v(.12 b²+.317 α b)≤.0975 b v. Squaring it out costs less than .045 v² since .0975²/(4·.054)<.045. This proves the desired single-factor bound on the rectangles.

Only case B with α≥.277 remains. Apply Variations V35. The contact saving and linear cost after the same move are now
    M=.067α²+.22b²−.242αb,      N=.049α²+.14b²+.367αb.
One has N²≤4·.045 M. For α in each interval [l,h] shown below, M/α² is bounded below using b/α≤.08/l and monotonicity there, and N/α≤.049h+.14·.08²/l+.367·.08:
    [l,h]       M/α² ≥      N/α ≤
    [.277,.4]    .01545     .05220
    [.4,.6]      .0274      .061
    [.6,1]       .03864     .07986
Each row implies the claim by squaring. Thus V35's .155v² can again be replaced by .20v² after absorbing the slope. Averaging over factors proves (64.1).

**Log bridge.** Suppose E[K₀/q]≥k E|∇log s|² for k>1. Then
    b E a s ≥ 1−Eq + 2(k−1) Var s.                             (64.2)
In fact Dlog s=1−q−bas+K₀/q−|∇log s|². Integrating gives the right side with E|∇log s|² in place of 2 Var s. For ℓ=log s, ordinary even stability gives E|∇ℓ|²≥E(1+q)(ℓ−Eℓ)². Finally the logarithmic mean is bounded by the arithmetic mean and hence the quadratic mean, so for two independent surface samples
    (s₁−s₂)²≤(q₁+q₂)(ℓ₁−ℓ₂)²/2 .
The right-hand expectation is E q(ℓ−Eℓ)²+Eq·Var ℓ, which is at most E(1+q)(ℓ−Eℓ)² by Eq≤1 from Q(1−u/U)≥0. This proves (64.2), with no restriction on the size of s.

**Margins.** In A, T63's Codazzi argument gives k=2(1−.16²)/(1+2·.16²)>1.8538, and ba≤e=.0512. In B use k=1.86 and e=.08. Set D=1−Eq, V=Var s, m=Es. Then D≥b/U>0 and
    D+V=1−m²≤b E a s≤e m
by (64.2). Hence (1−m)²≤(e/4)(D+V) since m/(1+m)²≤1/4. Combining (64.1) and (64.2) gives
    E Y−1≤−(.017−.45e/4) D − [ .534(k−1)−.45−.45e/4 ] V < 0.
Both brackets are positive in both regimes (second >.00016 in A and ≥.00024 in B). The nearest-point inequality in T63 therefore proves the claimed pressure lower bound.


Audit: independently checked both regimes, including T63 residual coefficients, high-ratio interval bounds, the two-sample logarithmic mean step and strict variance margins. The Jacobian inequality is the paired nearest-foot argument in V37. Neither regime is proved for all convex compact minimizers.

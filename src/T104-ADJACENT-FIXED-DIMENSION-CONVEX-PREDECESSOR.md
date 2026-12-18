# T104. A forced high-hazard convex predecessor in adjacent fixed dimension

**Statement.** Let k≥5, N=k+1, τ=τ_{k,k+1}, .5<τ≤m*≤.64. Suppose I=I_N satisfies I(m*)=j_k(m*), and either m*=τ or I<j_k on some interval just below m*. Use T99's regularity, stability, and concavity, S18 plus its checked width to initialize b₊(.5)≥b_N(.5), and R6's elementary rank comparisons. If m*>τ and the stated strict deficit occurs just below m*, there exists some s∈(.5,m*] with a compact convex fixed-N minimizing core at s, pressure b≤b_k(s), and

    U>R_k(b),   0≤E|x−Uν|²=d+bU−U²<1,   P+b(s−.5)≤C_k(b),

where R_i(b) solves R−(i−1)/R=b, r_i(v)=F_i⁻¹(v), b_i(v)=r_i(v)−(i−1)/r_i(v), C_i(b)=max_v[j_i(v)+b(v−.5)]. If s=m*, the same conclusion requires excluding a limiting rank-k sphere at that contact; this is automatic under the rank-k isolation statement S051 in the stable interior, or one may retain that limiting alternative. The predecessor can be the round N-ball at an earlier s<τ; it need not be a genuinely new shape. The argument is a localization, not a classification. For m*=τ the convex-predecessor existence still holds, but the limiting k-sphere alternative must be retained if the predecessor is at m*; there is no assertion of a deficit at that mass.

**Nonconvex intervals.** Put d=N−1 and b₊=−I′₊. At almost every twice differentiability point with no convex minimizer, b=b₊>0. The outward sign is H−u=−b. Then U=Eu<0 by S6 and the centered dilation test, while E t=d+bU by radial drift. Consequently |U|≤R_N(−b). Dilation gives

    −P I″ ≥ −Q(u)/U²=2+b/|U|+2Var u/U² ≥ 2+b/R_N(−b).

The admissibility and finite energy follow by the S6 cutoffs, or the smooth dilation of the set. Hence on an interval with convex winners only on a null set,

    Ξ(v)=R_N(−b₊(v))+r_k(v) is nonincreasing.                    (104.1)

In fact its a.e. derivative is ≤−1/P+1/j_k≤0, and the singular derivative is nonpositive because b₊ is nondecreasing. This argument does not require a smooth branch of minimizers. Measurability can for instance be obtained by closedness on compact volume ranges of the set of masses with a convex winner (Gaussian BV compactness and preservation of convexity in the positive-mass limit).

**Why such an interval cannot run from half to m*.** First variation gives b₋(m*)≤b_k(m*) since j_k is an upper support. Thus

    Ξ(m*−) ≥ R_N(−b_k(m*))+R_k(b_k(m*)) ≥ R_N(−b₀)+R_k(b₀),   b₀=1/√N.

The sum is increasing for positive b by the explicit square-root formula. Here b_k(τ)≥b_N(τ)>b₀: use R1 at the crossing and the separating mass θ(1/√N) of R6 strictly above F_N(√N). At half, writing z_i=(i/2)log(i/r_i(.5)²), R3's Berg–Pedersen monotonicity gives 1/3≤z_N≤z_k≤.55. Therefore

    Ξ(.5)≤√k e^(−z_k/k)+(N−1)e^(z_N/N)/√N ≤ √k e^(−1/(3k))+(N−1)e^(1/(3N))/√N .

For the second inequality the sum at common z is decreasing through [1/3,z_k]: it suffices that .55(1/k+1/N)<(3/2)log(1+1/k), which follows from log(1+1/k)≥1/N. To separate the displayed bounds, R_N(−b₀)=(N−1)/√N and

    √k−R_k(b₀) ≤ (1/√k−1/√N)/(2−1/k) ≤ k^(−3/2)/(4−2/k).

Use 1−e^(−x)≥x−x²/2 and (1−y)(e^(y/3)−1)≤y/3−5y²/18 for 0≤y≤1 (remaining power coefficients negative). Since 1/√k−1/√N≥1/(2N^(3/2)), the lower bound at m* exceeds the upper at half by at least

    k^(−3/2)[(4/9)(k/N)^(3/2)−1/18−1/(4−2/k)]>0

for k≥5 (both k-dependent terms increase). This contradicts (104.1) and proves that convex minimizing masses have positive measure below m*.

**Last convex occurrence.** Let s be the essential supremum of those masses below m*. Take a sequence of such masses increasing to s at differentiability points. Compactness gives a convex winner at s with pressure b=b₋(s), by the usual first variation limit for perimeter minimizers (or the actual smooth dilation formula, since perimeters converge and Gaussian moments are uniformly tight by local monotonicity with bounded pressures). For clarity in the latter argument one can instead choose one smooth compactly supported odd ambient variation with nonzero volume derivative in the limit: strict local convergence of the weighted perimeter measures and Reshetnyak continuity for homogeneous normal integrands suffice for passing its first variation. Since the total perimeters converge to the full limiting perimeter, this strict local convergence holds against compact continuous weights.

If s<m*, on (s,m*) the gap D=j_k−I≥0 is strictly convex, since I″≤−2/I a.e. there, j_k″=−(2−b_k/r_k)/j_k>−2/j_k, and the singular part of D″ is nonnegative. Thus b₋(s)<b_k(s), and

    D(s)≤(m*−s)(b_k(s)−b₋(s)) < (1−s)(b_k(s)−b₋(s))/π,

using (m*−s)/(1−s)≤.28. S10's derivative bound gives P/(1−s)>A_k(b). By the compact convex exterior comparison S10 its rank is >k, hence N; by S59 U>R_k(b). If s=m*, the same holds unless b=b_k(s), in which case the hazard is exactly A_k(b). A lower-rank limiting winner is then possible only in rank k and must be the sphere by S10 equality. At full rank S59 still gives strict U>R_k(b) unless that core is round, impossible at that hazard since A_N(b)>A_k(b). Finally E|x−Uν|²=d+bU−U²<1 and P+b(s−.5)≤C_k(b) follow directly. This proof uses ordinary fixed-ambient stability only and does not exclude a subsequent genuinely nonconvex interval.

**Internal review:** the coordinator checked the radius-sum monotonicity on nonconvex intervals, the one-sided and singular slope handling, the explicit half-to-terminal gap, passage of the limiting pressure, and the hazard-to-support deduction. This is a localization of a subsequent approach, not a replacement for [G029](G029-OFF-HALF-FINITE-ATTAINMENT.md) or an exclusion of the remaining fixed-dimensional nonconvex case.

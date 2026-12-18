
# Stability and isolation at round-cylinder seeds

## S49. Cylinder perturbation for actual minimizers via the rank gap

**Scope.** Let ambient n be fixed. Let E_j be actual symmetric Gaussian isoperimetric minimizers with natural perimeters P_j, converging in L¹(γ) to K₀=B_k(r)×R^{n−k} and with P_j→P(K₀). Assume
    k−1<r²<k+1
for k≥2. For k=1 allow any r>0. Then for all sufficiently large j, E_j is itself an origin-centered rank-k ball cylinder, modulo rotations and null sets. In this formulation assume the weighted-BV regularity, stationarity, and even stability framework of A2–A3 and the S6 convexity and cutoff lemmas. This does not assert that all arbitrary near minimizers are cylinders. The free-direction global collar is noncompact, so the full-dimensional annulus-clearing argument alone is not a proof for cylinders.

**Pressure convergence without assuming normal convergence.** Use one smooth compactly supported odd vector field X with flow Φ_t and m′₀=∫_{K₀}div_γ X>0. For example, take a nonnegative smooth cutoff near a regular patch of the boundary plus its antipode times the radial field in the first k coordinates. Put m′_j=∫_{E_j}div_γ X→m′₀. First variation and the area formula give
    P(Φ_t E_j)=P_j+λ_j m′_j t+O(P_j t²)
uniformly, since the weighted tangential Jacobians of this fixed compact flow have uniformly bounded first and second derivatives on all tangent planes. Thus λ_j are bounded. Along any subsequence λ_j→λ, lower semicontinuity at fixed t gives
    P(Φ_t K₀)≤P(K₀)+λ m′₀ t+O(t²).
Differentiate from both sides at zero to get λ=λ₀=(k−1)/r−r. In particular b_j=−λ_j→b₀>0. The same proof works with reflected indicators first if the limiting seed is the complement.

**Exact splitting.** By Gaussian divergence
    T_j=E_{∂E_j} x⊗ν=(1/P_j)∫_{E_j}(I−x⊗x)dγ→T₀,
with convergence by integrability and L¹ convergence. T₀=(r/k)Π onto the first k coordinates, hence U_j=tr T_j>0 eventually. S6 now yields convexity. Consequently the eigenvalues t of T_j are nonnegative and each zero splits off a free Gaussian line by S2. The lower gap on any positive t is the centered test of R27:
    (3−E q)t²−b_j(1+2Eν_v²)t≥0
for a unit eigenvector v. Thus t≥b_j/3≥b₀/6. This application can be made on the smooth compact convex core after splitting the lineality space: a closed centrally symmetric unbounded convex body with interior has a line through zero by normalizing a divergent sequence, and then splits that line by closed convexity. Conversely an exactly free direction gives a zero eigenvalue. The compact core is smooth and has positive curvature as in S4/S26; the stability tests lift to the original ambient by approximating constants on the free factors by even cutoffs. Alternatively the core is itself minimizing in its dimension since any better competitor lifts. In dimension one convexity already gives the centered interval, and its T is positive with t=b_j. The eigenvalue gap and convergence T_j→T₀ imply rank T_j=k for all sufficiently large j. This step removes all free Gaussian directions exactly rather than attempting to clear noncompact collars.

**Compact conclusion.** Rotate by orthogonal maps tending to the identity so that the positive spectral subspaces agree with the first k coordinates. The L¹ convergence persists, by rotation invariance and continuity of rotations in L¹ for the fixed limit set. Project away the free factors. The convex cores then converge in Gaussian measure to the k-ball. For every small ε>0 they eventually contain B_k(r−ε): otherwise a separating hyperplane omits a cap of fixed positive measure. They are also contained in B_k(r+ε): otherwise combine a point on the ray at radius r+ε with the fixed included B_k(r/2) by convexity to obtain a ball of fixed positive measure outside B_k(r). G2 in dimension k now gives the same-volume centered-ball lower bound with strict uniqueness (r²<k+1); the reverse upper bound follows by the lifted ball competitor. For k=1 no shell estimate is needed.

## S50. Profile consequence and orientation

Fix m₀∈(0,1). Suppose every minimizer at m₀ is a centered cylinder or its complement among a finite list of ranks and orientations, all satisfying the strict bounds of S49 in the ball orientation. Then throughout a neighborhood of m₀ every minimizer remains on that list, with its radius adjusted to the mass. Indeed a contrary sequence is precompact in L¹(γ) by weighted BV and tightness, its perimeter has limsup bounded by any of those nearby cylinder competitors, and lower semicontinuity shows that its limit at m₀ is a minimizer with converging perimeters. S49 applies after a fixed rotation and possible complementation. The profile is therefore the lower envelope of the listed smooth branches in this neighborhood. At half mass, J′_k(1/2)=(k−1)/r−r<0 in the ball orientation under the same radius assumption, while the complementary derivative is opposite; for larger mass only the ball orientation can minimize, and conversely at smaller mass. The k=1 version follows from J′_1=−r.

The hypothesis on **all** minimizers matters. Existence of one spherical minimizer at a mass, or value equality there, does not exclude competing nonround minimizers via this argument. No conclusion is made at the zero-pressure endpoint, at r²=k+1 with k≥2, or for escaping ambient dimensions.

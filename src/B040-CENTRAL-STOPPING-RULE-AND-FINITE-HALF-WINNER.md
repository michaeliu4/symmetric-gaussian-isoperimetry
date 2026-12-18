# B040. A central stopping rule and the finite half-winner alternative

Work in Gaussian probability perimeter. Let \(I=I_\infty\) be the dimension-free profile, \(J(m)=\inf_{k\ge1}j_k(m)\) the candidate envelope on the larger-mass side, and \(j_k(m)=\rho_k(F_k^{-1}(m))\). Use the internally audited [G029 off-half compactness and rank cap](G029-OFF-HALF-FINITE-ATTAINMENT.md), [V043–V044 small-pressure comparisons](V043-SHARP-SMALL-PRESSURE-RANK-ENVELOPE.md), and [B037 intercept comparison](B037-FINITE-DIMENSION-DETERMINATION.md). No projective-space classification or Chen formula is assumed. The small-pressure threshold is non-effective.

## Central stopping rule

Suppose \(I(a)=j_k(a)\) at even one \(a>1/2\), not necessarily on a whole known phase. At any \(1/2<m<a\), the variational slope \(-b\) of any minimizer is in the superdifferential of the concave profile \(I\). Hence
\[
 (a-m)b\le I(m)-I(a)\le j_k(m)-j_k(a),\qquad
                         b\le b_k(a):=-j'_k(a).
\]
The last inequality uses the concavity of the ordinary ball branch \(j_k\); the comparison does not require a differentiable true profile or equal slopes at the anchor.

If \(b_k(a)\) is in the universal sufficiently-small-pressure range of [V044](V044-UNIFORM-SMALL-PRESSURE-ALL-RANKS.md), the intercept inequality of B037 applies at every more central \(m>1/2\) (a rank-one winner is already round). It gives \(I(m)\ge J(m)\), hence equality and the round equality classification from V044. Equality of values extends to half by continuity. In particular an exact ball contact of any sufficiently large rank satisfies the requisite pressure cutoff: the ball itself is an ordinarily stable winner, so R27 gives \(b_k(a)\le2/\sqrt{k+1}\). The proof does not quantify which rank is large enough. This gives a finite stopping rule in principle for the central part of the successive-rank program, not a verification of all its intervening ranks.

## Equivalent central dichotomy

Either a finite-dimensional winner at half attains \(I(1/2)\), or on some right neighborhood of half the exact dimension-free profile is \(J\) (with round minimizers).

If a finite winner exists, it is already a counterexample to the prescribed target in its ambient dimension: \(I(1/2)\le1/\sqrt\pi\) using balls of unbounded rank, but every finite round rank has strictly larger half perimeter by the analytic [rank comparison R3](RANK-ALL-COMPARISONS.md). On the other hand, if no finite winner exists, the effective ranks of all winners tend to infinity as \(m\downarrow1/2\). Otherwise pick bounded ranks along a sequence of masses and pad their optimizers into a single finite ambient dimension. Gaussian BV compactness and continuity of \(I\) would then give a finite half winner. The rank cap makes all the associated pressures small. V043's strict comparison and B037 give exactness and roundness in the claimed neighborhood, which also implies \(I(1/2)=1/\sqrt\pi\).

For exclusivity, suppose there is an exact \(J\) neighborhood, regardless of how obtained. The winning round ranks in it must tend to infinity as \(m\downarrow1/2\), since \(j_k(1/2)>1/\sqrt\pi\) for each fixed rank. Their pressures tend to zero by R27, and concavity forces the right derivative of \(I\) at half to be zero. A finite half minimizer would thus have zero signed pressure by the first variations in both orientations. In any ambient \(N\ge3\) containing it, its two signed-distance sweeps stay below the prescribed zero-pressure width \(\rho_N(\sqrt{N-1})>1/\sqrt\pi\). This uses exactly the signed-distance estimate in [S18](STABILITY-COMPONENT-WIDTH-H02.md) at \(b=0\) and the independently checked [T35–40 width](TRANSPORT-GAUSSIAN-WIDTH-H02.md). The contradiction excludes the hypothetical finite winner. Dimensions one and two already have larger fixed half profiles by the known one- and two-dimensional results. The width step is needed: equality of values near half alone would not immediately exclude a nonround finite half equalizer.

Thus excluding all finite dimension-free half winners would settle the exact profile on a common central band in every sufficiently large prescribed dimension: use the corresponding adjacent ball contact inside the band and [B038](B038-WIDTH-INITIALIZES-THE-HAZARD-BARRIER.md) below it. This conclusion says nothing about any unresolved intermediate masses or the missing finite-rank bound at half.

**Internal review.** Transport checked the pressure supergradient, the exact-anchor argument, and the finite-dimensional padding/compactness alternative. This is a reduction and stopping criterion, not a new exact central band.

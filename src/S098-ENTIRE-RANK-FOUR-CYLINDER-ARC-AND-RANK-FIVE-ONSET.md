# S098. The full rank-four cylinder arc and the rank-five onset

Use probability-normalized Gaussian perimeter and the larger of a set's mass and its complement's mass, denoted by \(m\). Let \(j_k(m)\) be the round centered rank-\(k\) cylinder value in that orientation, and \(I_N,I_\infty\) the exact prescribed-dimensional and dimension-free symmetric infima. Put
\[
 c=\tau_{34}=.617634846697151\ldots,\qquad
 a=\tau_{45}=.60058488662869\ldots
\]
for the two adjacent exact round-cylinder intersections. The latter notation is fixed by the rigorous brackets in [G084](G084-CHI4-NEXT-ARC-CONTACT-APERTURE.md) and the independent knot calculation in [V066](V066-CHI4-RANK-FIVE-CONTACT-AND-EXACT-KNOT.md), not by rounded decimals.

**Theorem.** \(I_\infty(m)=j_4(m)\) on \([a,c]\). In every prescribed \(N\ge4\), the exact minimum on this interval is likewise \(j_4\). On the interior, only rank-four centered round cylinders minimize. At \(c\), exactly the rank-three and rank-four cylinders tie, as already proved in [S094](S094-ENTIRE-BALL-CYLINDER-ARC-AND-RANK-FOUR-ONSET.md). At \(a\), exactly the rank-four and rank-five cylinders tie whenever both fit; in \(N=4\) only the rank-four ball is available. The smaller-side mass interval is approximately **38.2365%–39.9415%** in every prescribed dimension where rank four fits. There is also a common nonempty but not explicitly quantified open interval immediately to the left of \(a\) on which rank five is the unique minimizing shape in every \(N\ge5\). In fixed ambient \(N=4\) a nonempty left neighborhood of \(a\) still has the rank-four ball as unique minimizer; this is a separate fixed-dimension comparison.

Neither the remainder of the rank-five interval, the prescribed half-mass value in \(N\ge4\), nor the full target follows. The geometric reduction and the angular/normal variations precede explicit finite rational scalar certificates in the current proof. There is no brute-force surface enumeration, but the scalar certificate should not be represented as a short closed-form geometric proof or as externally refereed work.

## Exhausting the prospective contact

S094 already gives an exact rank-four neighborhood to the left of \(c\). If a strict deficit to \(j_4\) exists on \([a,c]\), it persists to some point of \((a,c)\) by continuity. Take its largest limiting mass \(m_*\in(a,c)\); the upper neighborhood excludes \(m_*=c\). The dimension-free finite-attainment, compact convex core, and bounded-rank reduction of [G029](G029-OFF-HALF-FINITE-ATTAINMENT.md) permit padding approaching minimizers into one finite dimension and taking their Gaussian BV limit. This limit minimizes at \(m_*\), where \(I_\infty=j_4\) and the profile is exactly \(j_4\) immediately to its right. First variation on increasing mass gives \(0<b\le b_4(m_*)\) on its smooth compact convex effective core. As a dimension-free winner, it remains minimizing and stable on adjoining free lines.

The strict effective-rank exterior comparison [S059](S059-REAL-EFFECTIVE-RANK-RADIAL-TRANSFER.md) excludes ranks below four, and any rank-four contact is already the round cylinder. Its squared radius throughout this arc lies in \((3,5)\), so [S051](S051-QUADRATIC-LOCAL-STABILITY-OF-CYLINDERS.md) excludes a nearby approaching strict deficit in the common padded dimension by its uniform local Gaussian BV estimate. Higher round ranks are strictly worse within the open arc. [G084](G084-CHI4-NEXT-ARC-CONTACT-APERTURE.md) then gives the precise nonround aperture \(5\le n\le22\) and the requisite pressure floors. The entries below cover all its ranges, also with the nonround lower-knot contact pressure hypotheses:

| Effective rank | Exclusion |
|---|---|
| 5 | [V066](V066-CHI4-RANK-FIVE-CONTACT-AND-EXACT-KNOT.md), permitting only the true round rank-five sphere at \(a\) |
| 6 | [V069](V069-CHI4-RANK-SIX-CONTACT-EXCLUSION.md), simultaneous scalar/vector angular gauge with support-variance payment |
| 7–9 | [S097](S097-CHI4-RANKS-SEVEN-TO-NINE-CONTACT-EXCLUSION.md), spectral interpolation between radial and shape/normal observables |
| 10 | [G088](G088-CHI4-CONTACT-EXCLUSION-RANKS-FOURTEEN-AND-FIFTEEN.md) and [V067](V067-CHI4-COMPLETE-RANK-TEN-CONTACT-EXCLUSION.md) |
| 11–12 | [G088](G088-CHI4-CONTACT-EXCLUSION-RANKS-FOURTEEN-AND-FIFTEEN.md), [G089](G089-CHI4-CONTACT-EXCLUSION-RANK-THIRTEEN-AND-RANK-TWELVE-UPPER.md), [G090](G090-CHI4-CONTACT-EXCLUSION-RANKS-ELEVEN-TWELVE.md) |
| 13–15 | [G088](G088-CHI4-CONTACT-EXCLUSION-RANKS-FOURTEEN-AND-FIFTEEN.md), [G089](G089-CHI4-CONTACT-EXCLUSION-RANK-THIRTEEN-AND-RANK-TWELVE-UPPER.md) |
| 16–22 | [G087](G087-CHI4-CONTACT-EXCLUSION-RANK-SIXTEEN-AND-RANK-FIFTEEN-SHOULDERS.md), [G085](G085-CHI4-CONTACT-EXCLUSION-RANKS-17-22.md) |

Consequently the last hypothetical strict deficit has no allowed limit. The interior equality classification now follows from the same pressure test and exclusions directly on any winner, with no limiting argument. At \(a\) continuity gives equality and varying toward the established right-hand rank-four branch gives the same bound \(b\le b_4(a)\). The only added equality case is the rank-five sphere permitted by V066. At \(c\) use S094, rather than applying the lower branch's pressure bound to arbitrary equality cases. Since the rank-four cylinder realizes the dimension-free value, the result and equality classification restrict to each \(N\ge4\).

## First open neighborhood of rank five

Suppose there are masses \(m_i<a\) tending to \(a\) with a dimension-free winner that is not a round rank-five cylinder. Such winners have perimeter at most \(j_5(m_i)\). By the same local finite-attainment and compactness argument, they have a subsequential limit, in one fixed padded dimension at least five, which is a dimension-free winner at \(a\). If the limit is the rank-four cylinder, S051 gives perimeter at least \(j_4(m_i)\) for the nearby contenders. But \(j_4(m_i)>j_5(m_i)\) for \(m_i<a\) sufficiently close to the crossing, by the distinct slopes: \(b_4(a)>b_5(a)\). If it is the rank-five cylinder, its squared radius lies in \((4,6)\); the same S051 strict local inequality excludes every nearby nonround winner. These contradictions give one common left neighborhood of \(a\) as claimed. In fixed \(N=4\), the identical BV argument at \(a\) has only the rank-four ball as a possible limit; local stability instead gives its unique fixed-dimensional continuation.

**Fixed dimension four continuation.** [S099](S099-PRESCRIBED-DIMENSION-FOUR-PROFILE-AND-EQUALITY.md) now determines the rest of the profile in ambient dimension four through half mass. The rank-five neighborhood and the stated scope of this arc proof are unchanged.

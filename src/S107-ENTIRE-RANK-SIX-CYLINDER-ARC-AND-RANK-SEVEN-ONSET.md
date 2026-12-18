# S107. The entire rank-six cylinder phase

All perimeters here are in probability Gaussian units. Let \(m\) be larger-side mass and write \(I_N,I_\infty,j_k\) as in [S102](S102-ENTIRE-RANK-FIVE-CYLINDER-ARC-AND-RANK-SIX-ONSET.md). Put \(c=\tau_{56}=.589089498223908695\ldots\) and \(a=\tau_{67}=.5807187374610897\ldots\), the exact round-cylinder crossings bracketed in [G097](G097-CHI6-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md) and the [independent true-knot replay](V072-chi67-independent-knot.py).

**Theorem.** On \(a\le m\le c\) one has \(I_\infty(m)=j_6(m)\) and \(I_N(m)=j_6(m)\) in every prescribed \(N\ge6\). On the interior the only winners are centered rank-six cylinders up to rotation, complementation and Gaussian null sets. At \(c\) exactly the rank-five and rank-six cylinders tie. At \(a\) exactly the rank-six and rank-seven cylinders tie if both fit, and only rank six fits in \(N=6\). Its smaller-side mass range is about **41.0911%–41.9281%**. In \(N\ge7\) there is also a common unquantified open rank-seven-only interval just toward half past \(a\).

This is a geometric stationarity/stability proof with substantial exact auxiliary scalar certificates, not a brute-force classification of surfaces, not a computation-free theorem, and not external review. It uses no general projective classification or Chen dimension-free estimate. In particular it establishes neither the entire subsequent rank-seven phase nor the entire prescribed profile in dimension eight.

## Contact argument

S102 proves the value and equality at \(c\), and the open rank-six-only band on its left. If \(I_\infty<j_6\) anywhere in \([a,c]\), continuity gives an interior deficit, and let \(m_*\in(a,c)\) be the supremum of deficit masses. The off-half compactness theorem [G029](G029-OFF-HALF-FINITE-ATTAINMENT.md) pins a single bounded ambient dimension after padding. A limit of minimizing deficit sets is a minimizer at \(m_*\), because Gaussian BV compactness, lower semicontinuity and continuity give equality and perimeter convergence. Its effective core is compact convex smooth and stays minimizing upon adding free lines. Pressure \(b>0\) by strict concavity and symmetry, and \(b\le b_6(m_*)\) by first variation toward the established right side.

The strict exterior comparison [S059](S059-REAL-EFFECTIVE-RANK-RADIAL-TRANSFER.md) excludes ranks below six and forces the rank-six core to be the round model. Its squared radius is strictly between five and seven throughout the phase, so the [strict local BV estimate S051](S051-QUADRATIC-LOCAL-STABILITY-OF-CYLINDERS.md) in the common bounded ambient dimension rules out a nearby deficit sequence converging to it. A higher rank cannot be round at \(m_*>a\) by the ordered crossings. G097 therefore reduces to nonround compact cores in ranks 7–34 with the given hazard floor, pressure range and mass restrictions:

| Effective rank | Checked contact comparison |
|---|---|
| 7 | [V072](V072-CHI6-RANK-SEVEN-AND-EXACT-KNOT.md), retaining only the authentic round tie at \(a\), not at \(m_*>a\). |
| 8–9 | [S105](S105-CHI6-RANKS-EIGHT-NINE-CONTACT-EXCLUSION.md). |
| 10–12 | [S106](S106-CHI6-RANKS-TEN-TO-TWELVE-CONTACT-EXCLUSION.md). |
| 13–20 | [G102](G102-CHI6-CONTACT-EXCLUSION-RANKS-THIRTEEN-TO-TWENTY.md), with the exact middle rank-13 comparison [V073](V073-CHI6-RANK-THIRTEEN-MIDDLE-PRESSURES.md). |
| 21–23 | [G100](G100-CHI6-CONTACT-EXCLUSION-RANKS-TWENTY-ONE-TO-TWENTY-THREE.md). |
| 24–29 | [G099](G099-CHI6-CONTACT-EXCLUSION-RANKS-TWENTY-FOUR-TO-TWENTY-NINE.md). |
| 30–34 | [G098](G098-CHI6-CONTACT-EXCLUSION-RANKS-THIRTY-TO-THIRTY-FOUR.md). |

Consequently no strict deficit exists. An arbitrary interior contact is classified by the same pressure and rank tests directly. At \(a\) use continuity and the first variation toward the now proved right-hand \(j_6\) side. The upper bound \(b\le b_6(a)\) then gives the same nonround contact exclusions; V072 retains the genuine rank-seven tie and S059 gives the rank-six sphere. At \(c\) use S102's equality classification. Every prescribed \(N\ge6\) contains a realizing rank-six cylinder, so its minimizers are exactly the dimension-free ones that fit.

For the open onset, let dimension-free winners at masses \(m_i<a\) approach \(a\). The common finite ambient compactness from G029 gives a limit equal to a rank-six or rank-seven cylinder. Both are strictly locally stable by S051, since the two squared radii at the tie lie in their stable interiors. Near a rank-six limit S051 forces \(P_i\ge j_6(m_i)>j_7(m_i)\), impossible; near rank seven it excludes every other shape. This supplies the common onset, not its length. The [prospective rank-seven aperture](G101-CHI7-PROSPECTIVE-CONTACT-AND-PRESSURE-APERTURE.md) is the next separate task.

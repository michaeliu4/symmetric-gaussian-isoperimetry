# S110. The entire rank-seven cylinder phase

Use probability-normalized Gaussian perimeter, the larger-side mass \(m\), and \(I_N,I_\infty,j_k\) as in [S107](S107-ENTIRE-RANK-SIX-CYLINDER-ARC-AND-RANK-SEVEN-ONSET.md). Put
\[
 a=\tau_{78}=.57429374095852379\ldots,\qquad
 c=\tau_{67}=.5807187374610897\ldots
\]
for the exact ordered crossings (bounds in [G101](G101-CHI7-PROSPECTIVE-CONTACT-AND-PRESSURE-APERTURE.md) and [V074](V074-CHI7-RANK-EIGHT-AND-EXACT-KNOT.md)).

**Theorem.** On \([a,c]\),
\[
 I_\infty(m)=j_7(m),\qquad I_N(m)=j_7(m)\quad(N\ge7).
\]
In the interior the unique winning rank is seven. Exactly ranks six and seven tie at \(c\); at \(a\) exactly ranks seven and eight tie when both fit, and only seven fits when \(N=7\). All winners are the corresponding origin-centered round cylinders up to rotation, complementation to the opposite mass, and Gaussian-null changes. The smaller-side mass is about **41.9281%–42.5706%**. Also, for \(N\ge8\) and the dimension-free profile there is a common nonempty rank-eight-only interval just below \(a\) toward half mass.

The new exclusions in this assembly require substantial auxiliary exact arithmetic, not just a qualitative classification. All nine G105 rows and all 56 G106 rows were replayed independently by the coordinator, matching the author signs. The aperture and product-stability scope were also independently checked in the campaign. This is internal checking, not external refereeing. In particular the conclusion depends on the named packets and on a **free Gaussian line only for dimension-free minimizers**. It does not assert the entire rank-eight phase or a solution for all prescribed dimensions.

## First contact from the known side

S107 gives the value and all equality cases at \(c\), and a rank-seven-only open interval to its left. Suppose \(I_\infty<j_7\) somewhere in \([a,c]\). By continuity there is an interior deficit. Let \(m_*\) be the supremum of the deficient masses in this interval. Then \(a<m_*<c\), with \(I_\infty=j_7\) on \([m_*,c]\).

Use [G029](G029-OFF-HALF-FINITE-ATTAINMENT.md) on a compact off-half neighborhood. The effective ranks of the minimizing deficit sequence there are bounded, so after free padding it lies in a single finite ambient dimension. Gaussian BV compactness and lower semicontinuity give a limit of mass \(m_*\). Continuity and the definition of \(I_\infty\) force perimeter convergence and show that the limit itself is dimension-free minimizing. Its smooth compact convex effective core, with outward \(H=u-b\), remains minimizing after adding an arbitrary free Gaussian line, since the product has exactly the same mass and perimeter. In particular the odd tests underlying G105 and G106 apply. No assertion that an arbitrary prescribed-dimensional winner has this property is used.

By strict concavity and symmetry \(b>0\). The local first variation to the right supports \(I_\infty\) from above with derivative \(-b\), while the established right derivative is \(-b_7(m_*)\); hence \(b\le b_7(m_*)\). Rank one is excluded by the ordered crossings. In rank \(n\ge2\), [S059](S059-REAL-EFFECTIVE-RANK-RADIAL-TRANSFER.md), \(U^2\le n-1+bU\) and the S053 monotonicities give
\[
 A_7(b_7(m_*))=\frac{j_7(m_*)}{1-m_*}\le A_n(b)\le A_n(b_7(m_*)).
\]
The first inequality is strict unless the core is round. At fixed positive pressure the formal-rank exterior hazard \(A_n\) strictly increases with rank: in the S059 kernel the reciprocal at the pressure radius decreases strictly as this radius increases. Thus no lower rank fits, and rank seven must be the round cylinder. Its squared radius lies strictly between 6 and 8 throughout this arc. In the same bounded ambient space, [S051](S051-QUADRATIC-LOCAL-STABILITY-OF-CYLINDERS.md) then gives \(P_i\ge j_7(m_i)\) for the approaching deficit sequence, a contradiction: the corresponding rank-seven comparison cylinders of masses \(m_i\) converge to the limiting cylinder.

A higher-rank sphere cannot tie strictly inside the arc by the ordered crossings. For a higher-rank nonround limit, [G101](G101-CHI7-PROSPECTIVE-CONTACT-AND-PRESSURE-APERTURE.md) now applies, using the endpoint established by S107. Its hazard floor, ordinary rank cap, and pressure and mass cuts leave only ranks 8 through 40, exhausted as follows:

| Effective rank | Contact comparison |
|---|---|
| 8 | [V074](V074-CHI7-RANK-EIGHT-AND-EXACT-KNOT.md) retains just the authentic round tie at \(a\). |
| 9 | [V075](V075-CHI7-RANK-NINE-SIGNED-TRACE-CREDIT.md) |
| 10 | [V076](V076-CHI7-RANK-TEN-SHIFTED-SPECTRAL-VARIANCE.md) |
| 11–13 | [Stability S94](S094-CHI7-RANKS-ELEVEN-TO-THIRTEEN.md) |
| 14 and 16 | [G105](G105-CHI7-FREE-LINE-EXCLUDES-RANKS-FOURTEEN-AND-SIXTEEN.md), with free line |
| 15 and 17–28 | [G106](G106-CHI7-ALL-REMAINING-FREE-LINE-RANKS.md), with free line: A covers 15 and 17–20, B covers 21–24, C covers 25–28. |
| 29–35 | [G104](G104-CHI7-CONTACT-EXCLUSION-RANKS-TWENTY-NINE-TO-THIRTY-FIVE.md) |
| 36–40 | [G103](G103-CHI7-CONTACT-EXCLUSION-RANKS-THIRTY-SIX-TO-FORTY.md) |

Therefore there is no deficit.

## Equality, free lines, and the next onset

An arbitrary dimension-free winner in the open interval satisfies the same pressure and rank bounds without taking a limit. The same is true at \(a\) by continuity and the first variation to the proved right-hand \(j_7\) side: even at this corner only \(b\le b_7(a)\) is needed, not equality of slopes. Such a winner is again dimension-free minimizing after removal of any inactive factors and after padding. This is precisely why the G105 and G106 free-line tests still apply to a putative nonround lower-knot winner. The exclusions leave the round seven-ball in the interior and only the two round ranks seven and eight at \(a\). S107 handles \(c\). Since every \(N\ge7\) contains a realizing rank-seven model, its prescribed minimizers on the closed arc are exactly the dimension-free winners that fit.

Finally take dimension-free winners approaching \(a\) from below. G029 again gives a common finite ambient space and a limiting rank-seven or rank-eight round cylinder after passage to a subsequence. At \(a\) both radii lie strictly inside their stable bands, \(6<r_7^2<8,\ 7<r_8^2<9\), by the knot bounds. The local comparison S051 near a rank-seven limit would force \(P_i\ge j_7(m_i)>j_8(m_i)\), impossible. Near a rank-eight limit it forces \(P_i\ge j_8(m_i)\), with equality only for a rotation of that cylinder. This proves the asserted common open onset by contradiction. No explicit length of the onset follows.

**Coordinator cold audit:** the contact-limit/no-deficit step, pressure bound at the corner, stable interior radii and product-test scope were all checked against G029/G101/S051. Geometry separately read the same limiting and free-line steps.

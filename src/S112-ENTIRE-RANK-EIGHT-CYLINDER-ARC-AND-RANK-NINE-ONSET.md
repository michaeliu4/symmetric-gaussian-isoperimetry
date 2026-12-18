# S112. The entire rank-eight Gaussian cylinder phase

Use probability-normalized Gaussian perimeter and the larger-side mass \(m\). Write \(I_N\) and \(I_\infty=\inf_N I_N\) for the prescribed and dimension-free centrally symmetric profiles. Let \(j_k\) be the centered rank-\(k\) ball's one-variable perimeter profile. Put
\[
 a=\tau_{89}=.56917072221852764\ldots,\qquad
 c=\tau_{78}=.57429374095852379\ldots
\]
for the exact ordered crossings. The directed constants at \(a\) are in [V077](V077-CHI8-RANK-NINE-AND-EXACT-KNOT.md) and the [χ8 aperture](RANK-R121-123-CHI8-PROSPECTIVE-APERTURE.md). The upper endpoint and a common rank-eight-only interval immediately to its left are proved in [S110](S110-ENTIRE-RANK-SEVEN-CYLINDER-ARC-AND-RANK-EIGHT-ONSET.md).

**Theorem.** On \([a,c]\), \(I_\infty(m)=I_N(m)=j_8(m)\) for \(N\ge8\). The only optimal rank in the open interval is eight. Exactly ranks seven and eight tie at \(c\); exactly eight and nine tie at \(a\) when both fit. No nonround winners occur. Up to rotations and null changes, take the stated cylinder, or its complement for the other mass. This is the smaller-side band **42.5706%–43.0829%**. For \(N\ge9\) and in the dimension-free profile there is also a common nonempty rank-nine-only interval immediately below \(a\), toward half mass.

## A genuine interior first contact would be impossible

Assume a strict deficit \(I_\infty<j_8\) anywhere on the closed arc. By continuity and the already-proved onset from \(c\), the supremum \(m_*\) of its deficient masses lies in \((a,c)\) and satisfies \(I_\infty(m_*)=j_8(m_*)\), with equality on \([m_*,c]\). Use [G029](G029-OFF-HALF-FINITE-ATTAINMENT.md) on a compact neighborhood of \(m_*\), uniformly bounding ranks of the deficit winners by positive pressure. Put them into a single finite ambient dimension by padding and take a Gaussian BV limit. The limit is dimension-free minimizing by continuity, lower semicontinuity and the variational definition of \(I_\infty\); total perimeters therefore converge. By G029 its essential factor is smooth compact convex, with outward \(H=u-b\), \(b>0\).

Its first variation is an upper support for the true profile. The established equality on the right gives \(b\le b_8(m_*)\) without a differentiability hypothesis at the contact. Since the factor is a **true dimension-free winner**, adding a Gaussian line remains minimizing; this justifies the free-line tests below. No such padding is used for arbitrary prescribed-dimensional minima.

Rank one is excluded by the ordered scalar crossings. For \(n\ge2\), the strict exterior hazard [S059](S059-REAL-EFFECTIVE-RANK-RADIAL-TRANSFER.md) applies:
\[
 A_8(b_8(m_*))=\frac{j_8(m_*)}{1-m_*}
    \le A_n(b)\le A_n(b_8(m_*)).
\]
At fixed pressure the hazard strictly increases with effective rank. Thus no smaller rank fits, and equality in rank eight requires a round ball. The radius of that ball lies strictly inside the ordinary stable band \(7<r_8^2<9\), so the dimension-preserving local BV comparison [S051](S051-QUADRATIC-LOCAL-STABILITY-OF-CYLINDERS.md) applies in the already chosen common ambient space to the approaching winners (with varying masses). It would give \(P_i\ge j_8(m_i)\), a contradiction.

Higher-rank balls cannot tie in the interior by the ordered crossings. At a higher-rank nonround core, the pressure and mass aperture of R121–123a applies. Its edge hazard excludes ranks \(n\ge48\); the rest are exhausted by the following scoped comparisons.

| Effective rank | Verified comparison at the prospective contact |
|---|---|
| 9 | [V077](V077-CHI8-RANK-NINE-AND-EXACT-KNOT.md) retains only the genuine round tie at \(a\). |
| 10 | [V078](V078-CHI8-RANK-TEN-CONTACT-EXCLUSION.md) |
| 11–14 | [S097](S097-CHI8-RANKS-ELEVEN-TO-FOURTEEN.md) |
| 15–20 | [V81](V081-CHI8-EXCLUDES-CONTACT-RANKS-FIFTEEN-THROUGH-TWENTY.md) |
| 21 | [V82A](V082A-CHI8-RANK-21-AUTHOR-CHECKS.md), with all replays now complete |
| 22–25 | [V82B](V082B-CHI8-EXCLUDES-CONTACT-RANKS-22-TO-25.md) |
| 26–32 | [G115 upper pressures](G115-CHI8-UPPER-PRESSURE-RANKS-26-32.md) and [G116 lower pressures](G116-CHI8-LOWER-PRESSURE-RANKS-26-32.md) |
| 33 | [G113](G113-CHI8-EXCLUDES-RANK-THIRTY-THREE.md) |
| 34 | [G110](G110-CHI8-EXCLUDES-RANK-THIRTY-FOUR.md) |
| 35–38 | [G109](G109-CHI8-EXCLUDES-RANKS-THIRTY-FIVE-TO-THIRTY-EIGHT.md) |
| 39–43 | [G108](G108-CHI8-EXCLUDES-RANKS-THIRTY-NINE-TO-FORTY-THREE.md) |
| 44–47 | [G107](G107-CHI8-EXTREME-RANKS-FORTY-FOUR-TO-FORTY-SEVEN.md) |

This contradicts the last interior contact and proves the value. The contact exclusions include substantial exact scalar signs; they do not enumerate geometric specimens and are not computation-free.

## Equality and the next onset

At every open-arc winner and at \(a\) the same first variation pressure bound follows from the proved right-hand \(j_8\) branch. At the corner \(a\) this uses only the inequality \(b\le b_8(a)\), not equality of one-sided slopes. Free-line stability is still legitimate for any putative nonround lower-knot winner because it is actually dimension-free minimizing. Thus the same list rules out nonround shapes, and the scalar profile gives exactly ranks eight and nine at \(a\). The upper endpoint cases belong to S110. A prescribed ambient \(N\ge8\) contains an attaining rank-eight model, so its winners on this arc are exactly the dimension-free winners that fit.

Finally use G029 for a sequence of winners with masses tending up to \(a\) from below. After passing to a common finite ambient dimension, the limit is a round rank-eight or rank-nine cylinder at the tie. The squared radii at \(a\) lie in the strict local stability intervals \(7<r_8^2<9\) and \(8<r_9^2<10\). S051 near the first limit would give \(P_i\ge j_8(m_i)>j_9(m_i)\), impossible by the rank-nine competitor. Near the second it gives \(P_i\ge j_9(m_i)\) with equality only for the corresponding cylinder. This proves a common nonempty exact onset to the left of \(a\) by contradiction; it gives no numerical length for that onset.


**Independent campaign verification.** The coordinator matched all 117 newly completed exact pressure-strip outputs since Hour 9, plus the exact parameter and transfer preflights. Transport and Stability independently cold-read the contact-limit, same-rank comparison, genuine free-line scope and both equality knots. This does not rely on a projective classification or an external result claiming the dimension-free profile.

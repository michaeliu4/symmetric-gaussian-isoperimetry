# S102. The entire rank-five cylinder phase

Use Gaussian probability perimeter and larger-side mass \(m=\max(c,1-c)\). Denote by \(I_N\) the true symmetric profile in prescribed dimension \(N\), and by \(I_\infty=\inf_N I_N\) the dimension-free profile. Write \(j_k(m)=\rho_k(F_k^{-1}(m))\). Let
\[
 c_0=\tau_{45}=.60058488662869\ldots,\qquad
 a=\tau_{56}=.5890894982239086950468937\ldots
\]
be the actual adjacent round-cylinder knots. Rounded masses are descriptive only.

**Theorem.** \(I_\infty(m)=j_5(m)\) for \(a\le m\le c_0\), and \(I_N(m)=j_5(m)\) in every prescribed \(N\ge5\). On the interior only rank-five centered round cylinders minimize, up to rotation, Gaussian null sets and complementation to the requested mass. At \(c_0\) the winners are ranks four and five as already established in S098. At \(a\) the winners are ranks five and six when those ranks fit, and only rank five in \(N=5\). The smaller-side mass range is approximately **39.9415%–41.0911%**. In all \(N\ge6\), a common nonempty, not quantified, interval immediately beyond 41.0911% smaller-side mass has the rank-six cylinder as the unique minimizer.

This phase uses Gaussian geometric stationarity, ordinary and product stability as specified in the dependencies, and finite rational scalar certificates. It is not an enumeration of surfaces, not a computation-free proof of the signs, and not an external verification or claim of historical priority. No projective classification or Chen dimension-free estimate is used.

## Proof of the phase and equality

[S098](S098-ENTIRE-RANK-FOUR-CYLINDER-ARC-AND-RANK-FIVE-ONSET.md) supplies the whole rank-four phase, equality at \(c_0\), and an open rank-five-only interval immediately to the left. The exact \(\chi_5/\chi_6\) crossing is bracketed in [G091](G091-CHI5-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md); [independent rational knot replay](G097-chi56-independent-knot.py) brackets the true radius much more finely.

Suppose there is a strict deficit of \(I_\infty\) below \(j_5\) on \([a,c_0]\). By continuity there is a strict deficit at some interior mass, and take the supremum \(m_*\) of all such masses. The known rank-five neighborhood of \(c_0\) makes \(m_*<c_0\), and \(m_*>a\). The off-half finite-attainment and compactness theorem [G029](G029-OFF-HALF-FINITE-ATTAINMENT.md) gives a finite-dimensional minimizing limit of the deficit sequence after padding to a single ambient dimension. Lower semicontinuity and continuity of the profile give perimeter convergence and exact equality at the limit. The limit is a compact smooth convex effective core and is still minimizing with any number of free lines. Varying toward masses just to the right of \(m_*\), where \(I_\infty=j_5\), gives \(0<b\le b_5(m_*)\).

The S059 strict exterior comparison and boost in G091 exclude ranks below five; any rank-five contact is a sphere. A deficit sequence cannot converge to this sphere, because \(r_5^2\in(4,6)\) throughout the phase and [S051](S051-QUADRATIC-LOCAL-STABILITY-OF-CYLINDERS.md) gives strict local BV comparison with that cylinder, in the common padded dimension and for nearby masses. Higher spherical ties do not occur at any \(m_*>a\) by the ordered crossings. G091 then leaves only nonround effective ranks 6–28 with the listed pressure and mass restrictions:

| Effective rank | Checked comparison |
|---|---|
| 6 | [V070](V070-CHI5-RANK-SIX-AND-EXACT-KNOT.md), with exact double zero at the genuine \(\chi_5/\chi_6\) knot. Its sole remaining shape is the round rank-six sphere at \(a\), not at \(m_*>a\). |
| 7–9 | [S101](S101-CHI5-RANKS-SEVEN-TO-NINE-CONTACT-EXCLUSION.md), support-variance price and angular gradient gauge. |
| 10–12 | [G096](G096-CHI5-CONTACT-EXCLUSION-RANKS-TEN-TO-TWELVE.md). |
| 13–14 | [G095](G095-CHI5-CONTACT-EXCLUSION-RANKS-THIRTEEN-FOURTEEN.md). |
| 15–18 | [G094](G094-CHI5-CONTACT-WITNESSES-RANKS-15-18.md). |
| 19–22 | [G093](G093-CHI5-CONTACT-WITNESSES-RANKS-19-22.md). |
| 23–28 | [G092](G092-CHI5-CONDITIONAL-CONTACT-EXCLUSION-RANKS-23-28.md). |

This is a contradiction. Classify interior equality cases by the same tests directly on a winner, and use the result at \(c_0\) from S098. At \(a\) use continuity and the first variation toward the now established right-hand rank-five phase, which gives the same \(b\le b_5(a)\) for every minimizer. The strict exterior comparison and all the nonround contact exclusions apply under precisely that one-sided pressure bound. V070 retains the exact round rank-six tie; higher round ranks are strictly above by ordered crossings. Since a rank-five cylinder fits in every \(N\ge5\), equality for \(I_\infty\) also gives the stated fixed-ambient restriction.

Finally, use G029 to pad an arbitrary sequence of dimension-free winners at masses \(m_i<a\) approaching \(a\) into a single ambient dimension and take a limit. The limit is one of the two equality cylinders at \(a\). If it is rank five, S051 bounds the nearby perimeters from below by \(j_5(m_i)>j_6(m_i)\), contradicting optimality. If it is rank six, \(R_6(a)^2\in(5,7)\) and the same local comparison excludes every nonround winner and any differing rank. This supplies the common open onset interval, but not its size or the entire rank-six phase. [G097](G097-CHI6-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md) gives the next, still unresolved contact problem, whose right-endpoint premise is now supplied here.

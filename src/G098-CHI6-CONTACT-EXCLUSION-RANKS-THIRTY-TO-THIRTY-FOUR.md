
## G93. Sixth branch: direct geometric high-rank exclusion (30–34)

Under the smooth compact convex effective-core hypotheses and pressure aperture of [G097](G097-CHI6-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md), effective ranks **30–34 are impossible**. This also applies to nonround lower-knot winners satisfying that same aperture. It does not address ranks below 30. No angular spectral or matrix estimate is needed in this sector.

Write \(m_0=.58071873,\omega=m-m_0\). Throughout \(\tau_{67}\le m\le\tau_{56}\), we have
\[
0\le\omega\le.00838,\qquad
P=j_6(m)\le .54716683-.42130\omega-1.5\omega^2,
\qquad\omega\ge\omega_0=\max(0,.29(b_0-.42131)).
\tag{93.1}
\]
Indeed \(j_6(m_0)<.54716683,\ .42130<b_6(m_0)<.42131\), and
\(3<b_6'=(1+5/r_6^2)/j_6<3.4\) by the endpoint radii \(2.456<r_6<2.48\) and the endpoint perimeter bounds \(.54352<j_6<.54717\). Use \(b_0\le b\le b_6(m)\). These inequalities also follow directly from the even recurrence \(1-F_6(r)=e^{-z}(1+z+z^2/2),\ z=r^2/2\), with the G097 endpoint brackets. Further \(.92264<P/m<.942224\) by monotonicity and \(P(\tau_{56})>.54352303\).

Use the G82–83 geometric transfer exactly as in G88 with \(z=0,\ 0\le b-\delta\le.42130,\ Z=.54716683+(b-\delta)(T-.41928127)\). By (93.1), \(P\le.54716683-(b-\delta)\omega\). Retain the S71 correction and use [R111–112](R111-113-CHI6-SUPPORT-AND-COVARIANCE-APERTURE.md) radii. The following rows cover the respective pressure ranges by G097 and R27.

    n     b₀       b₁     h      R
    30   .3394    .3593  2.58  32.4
    31   .3383    .3536  2.58  33.1
    32   .3372    .3482  2.66  33.7
    33   .3363    .3430  2.66  34.3
    34   .3353    .3381  2.74  34.9

The 47 integers in each row of the [exact replay](G098-chi6-ranks-30-34-replay.py) use G83's order and units. All scaled moduli are below 3; those of the five-degree v are below .56. Use G88's Taylor convention (seed centers 2 to 13, put both zero from center 14). Here \(L(y)>10^{-20}\) at each seed, \(\max L=L(\sqrt n)<3.28\), and \(L(13.5)<5.3\cdot10^{-20}\). Thus G88's seed error and the geometric Cauchy remainder \(3.28e^4\cdot4^{-33}/(1-1/4)\) still give error below \(10^{-17}\) in both L and T. On \(1.86\le r\le34.9,\ |s|<3.13,\ |s'|,|s''|<1\), and hence \(|v|,|v'|,|v''|<10^4\); the multiplying bracket of L in G82 has modulus below \(10^9\) by substitution, so \(10^{-6}\) more than covers the perturbation.

G83's degree-64 radial and degree-four downward angular Bernstein test gives \(B_i(Jv)>.000019 B_i(J)\) and every retained normalized angular coefficient \(>10^{-5}\), depth at most nine, for all five rows; see the [output](G098-chi6-ranks-30-34-replay.out). This finishes the strict geometric contradiction. The scalar inequalities use substantial explicit arithmetic; this does not remove that burden for a general theorem.

**Internal check:** the coordinator independently replayed all five rows with identical output and checked their pressure, mass and support interfaces. These exclusions leave effective ranks 7–29 in the rank-six contact aperture. They do not establish the rank-six cylinder arc.
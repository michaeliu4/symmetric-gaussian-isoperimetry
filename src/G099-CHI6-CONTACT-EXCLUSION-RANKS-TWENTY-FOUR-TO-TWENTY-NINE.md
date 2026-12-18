# G099. Rank-six contact exclusions in ranks twenty-four through twenty-nine

The following comparison from Geometry G94 uses [G098](G098-CHI6-CONTACT-EXCLUSION-RANKS-THIRTY-TO-THIRTY-FOUR.md) and the preceding rank-five gauge method. The coordinator reran the full [checker](G099-chi6-ranks-24-29-replay.py), matching all [author output](G099-chi6-ranks-24-29-replay.out) lines. The rank-29 covariance supplement has an independent [replay](R113a-chi6-caps-replay.py). These are only contact exclusions.

## G94. Sixth branch: arresting the next six ranks with the angular gauge

Within G097's contact aperture, including the corresponding nonround lower-knot cases, effective ranks **24–29 are impossible**. The same angular compensator is used across each rank's entire pressure range. This is a restricted geometric comparison, with a substantial scalar arithmetic check.

Use the geometry of V69 §§1–3 and G91, with the data changed as follows. Put \(m_0=.58071873,\ W=F_n(r)-m_0,\ \omega=m-m_0,\ p_0=.54716683,\ p_\omega=p_0-.42130\omega-1.5\omega^2\). Then G93 (93.1) applies. In the harmonic witness of V69 use \(e=.20,\ \zeta=.4,\ \mu=.35,\ z=4.4\), replacing .537976 throughout by \(p_0\). Retain the row-dependent G90 support price \(\mathcal B(u)\), \(D_0\le1/U_*,\ U^2\le d+bU\le U_*^2,\ \eta=(U_c-\zeta)/n\), with \(\Lambda=\theta\lambda\alpha^2 p_0(n+4)/(4n)\). Use R111 for upper radius, R112 at the least upper centigrid pressure for lower support h, R113 (supplement R113a for rank 29) at the lower pressure for \(C_*\ge3-Eq\). Take the following subdivisions:
   
    n   successive pressure boundaries          upper radius
    24  .3473  .37 .39 .4                       28.4
    25  .3458  .37 .3923                        29.1
    26  .3444  .37 .385                         29.8
    27  .3430  .36 .378                         30.5
    28  .3418  .36 .3714                        31.1
    29  .3405  .3652                            31.8

In V69's \(Q_K\) include also the S71 correction \(L w [G-d(1-bu/2)]\), with \(w\ge0\) the G83 scalar after k (positive only on rank 29). Allow \(.1\le\theta\le4\). Thus \(Q_K\) as a function of \(\omega\) need not be concave; its quadratic coefficient is \(u(1.5-\theta)\le1.5u\). At both endpoints of each pressure interval crossed with both endpoints \(\omega_0,\ .00838\) of (93.1), test
\[
 Q_K-\tfrac14(b_1-b_0)^2 u(k+L\ell v)
       -\tfrac38(.00838-\omega_0)^2u-10^{-6}>0 .
\]
Separate chord bounds suffice, including the mixed \(u(b-\delta_p)(W-\omega)\) which is bilinear in pressure and mass. The pressure bound is unchanged because the gauge cost is a nonnegative multiple of a square of an affine function of b plus terms independent of b.

Use geometry-G94.py with G91's ROWS format. The 54 scaled entries have moduli below 3; insert the interior centigrid knots .12 through 2.99 in G90's spectral intervals. All degree-16 spectral coefficients exceed \(1.36\cdot10^{-6}\), and \(C+\Lambda b_1U_*^2/(2n)>9\cdot10^{-9}\). The Taylor construction and tail convention are as in G93 (for \(13\le n\le29\), \(L(y)>10^{-29}\) at centers 2 to 13, still more than sufficient). Uniform bounds over these rows by the triangle inequality in \(|s|<3.13,\ |s'|<1,\ |rs'|<2.13\) are
\[
 |\phi|<35,\quad |r\phi'|<150,\quad |\Psi|<.30,\quad
 |\Psi'|<.35,\quad |\psi|,|\psi'|<.021,\quad
 |a|<35000,\quad |c|<28,\quad J_3<50000,
\]
using V69's notation and \(L<3.3,\ |T|<1.01\) including Taylor perturbations. The derivatives of \(a,c,r\phi'\) with respect to either L or T have moduli below \(2,.01,10\) respectively. The v field and first two derivatives have moduli below \(10^4\). Hence each of the two partial derivatives of the scalar expression has modulus below \(10^{10}\), so the \(10^{-17}\) Taylor errors are paid for by the subtraction. No denominator is approximated. As in V69, clear by \(r^3(r+4)^{14}\) and use degree 96 on the radial half-cells with G83's downward degree-four support test. This yields \(B_i(Jv)>.000018 B_i(J)\), normalized angular coefficients \(>10^{-5}\), depth at most eight. See geometry-G94.out (price lines first, then radial lines, each in row order). This contradicts the nonpositive integrated comparison in the claimed scope.

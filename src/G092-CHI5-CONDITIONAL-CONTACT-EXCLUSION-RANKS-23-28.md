# G092. Conditional rank-five contacts cannot have ranks 23–28

Geometry G88, under [G091](G091-CHI5-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md) and the [support packet](R103-104-CHI5-NECESSARY-APERTURE.md). The coordinator reran all six exact rational witness rows with strict signs; see [replay](G092-chi5-high-rank-replay.py) and [output](G092-chi5-high-rank-replay.out). No claim that the prerequisite rank-four/five knot is proved or that the rank-five arc is established.

## G88. High-rank exclusion on the rank-five contact: 23–28

Within G87's pressure and mass aperture, including the analogous nonround aperture at the lower knot, **effective ranks 23 through 28 are impossible**. This is a branch-specific exclusion, conditional on the stated contact hypotheses, not a classification of other ranks. The argument uses the earlier G82–83 transfer, with a simpler correction on five rows. The final scalar inequalities have a sizeable exact arithmetic check.

Use precisely the corrected G83 expression, including \(w\ge0\) but with \(z=0\), so there is no spectral price or mean-support bound to check here. Replace \(m_0=.60058488\) by .58908949, \(1-m_0\) by .41091051, the perimeter upper bound .537976 by .54352304, and the upper limit .52131 on \(p=b-\delta\) by .46360. The area inequality \(P\le.54352304-p(m-m_0)\) follows by G87 and \(b_5(m_0)>.46360\). All other algebra in G82–83 is unchanged. In fact the quadratic multiplier \(\zeta\) in G83 vanishes for ranks 24–28, leaving cubics in the support. The rows are the following. The pressure endpoints use G87 and R27; h and R are from R104 and R103 respectively, using \(.895<P/m<.92265\) and \(b\ge.369\).

    n   b₀       b₁     h      R
    23  .37628   .4083  2.40   25.7
    24  .37465   .4     2.48   26.3
    25  .37312   .3923  2.48   27
    26  .37167   .385   2.58   27.6
    27  .37031   .378   2.66   28.2
    28  .36901   .3714  2.66   28.8

Use the 47 integers of G092-chi5-high-rank-replay.py in exactly G83's order and units, with all scaled moduli \(<3\). The G82 Taylor convention now uses \(2\le y\le29\), replacing L and T by zero from \(y=14\), not 13. The same index-560 seed sums and rounding are valid at \(y=13\), by the alternating remainder (before multiplying by \(\alpha_n y^n\) the error there is below \(10^{-210}\)). In this range \(L(y)>10^{-23}\) at all integer seed centers. The real global maximum of L is at \(\sqrt n\) and below 3, so the Cauchy Taylor error remains below \(10^{-17}\); \(L(13.5)<3\cdot10^{-22}\) and \(T\le L/(r^2-d)\) for \(r\ge13.5\). As in G82, \(|s|<3,\ |s'|,|s''|<1\), so the perturbation is covered by \(10^{-6}\) (here the v coefficients even have moduli below .37). The G83 radial degree-64 and angular degree-four downward Bernstein test gives \(B_i(Jv)>.000019 B_i(J)\) and all retained normalized angular coefficients above \(10^{-5}\), at depth at most eight, on all six rows (G092-chi5-high-rank-replay.out). This proves the strict contradiction in the indicated range.
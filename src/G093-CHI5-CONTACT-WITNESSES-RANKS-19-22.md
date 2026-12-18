# G093. Prospectively exclude effective ranks 19–22 on the rank-five arc

Geometry G89, under [G091](G091-CHI5-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md) and [R103–104](R103-104-CHI5-NECESSARY-APERTURE.md). Geometry's original exact replay passed all 18 rows; no new coordinator cold audit is yet counted here. The covariance-price phase was independently checked by Geometry against Rank's proof. [Replay](G093-chi5-ranks-19-22-replay.py) · [Output](G093-chi5-ranks-19-22-replay.out).

## G89. Shifted-tensor coupled pressures in ranks 19–22

Under G87's contact hypotheses with the analogous nonround case at the lower knot, **effective ranks 19–22 are impossible**. Thus G87–89 reduce the new comparison to ranks 6–18. This is not a result for arbitrary stationary sets lacking these hypotheses, or a general solution.

Use G88's constants, including the \(y\ge14\) tail convention, with the additional angular estimator exactly as in G86. Thus
\[
 W=.41091051-T,\qquad f=W-L/n+.54352304\mu,\qquad
 0\le\omega=m-.58908949\le.01150,\qquad\zeta=.4.
\]
Replace every .537976 in G86 (including the projection price) by .54352304. Use the two indicated \(\omega\) endpoints. In ascending ranks 19–22, R103 gives radii 22.9, 23.7, 24.3, 25. The following pressure partitions show for each cell its R104 h and R105/R105a upper price \(A_*\), or a dash if the angular estimator is not used at all (\(\theta=0\); 0 in the replay is **not** a price claim). Where two price strips are joined, take the larger price, valid because only the *traceless* shifted moment needs to be bounded. In particular \(\mu\) is free even across merged cells.

    n    b₀       b₁       h     A*
    22   .37802   .39      2.58  –
    22   .39      .41      2.40  .032
    22   .41      .4171    2.31  –
    21   .37988   .39      2.58  –
    21   .39      .41      2.40  .04
    21   .41      .42      2.31  .02
    21   .42      .4265    2.23  –
    20   .38187   .39      2.58  –
    20   .39      .40      2.48  .048
    20   .40      .42      2.31  .039
    20   .42      .43      2.23  .019
    20   .43      .4365    2.15  –
    19   .38401   .39      2.58  –
    19   .39      .40      2.48  –
    19   .40      .42      2.31  .046
    19   .42      .43      2.23  .029
    19   .43      .44      2.15  .020
    19   .44      .4473    2.07  –

Use G093-chi5-ranks-19-22-replay.py's ROWS with G86's ordering and scales and G88's area bound. The 48 scaled integers have moduli below 3, \(0\le\theta<2,\ z=0\). The angular coefficients have \(|a_0|<.75,\ |a_1|<.01,\ |c_i|<.27,\ |\alpha|<.21,\ |\delta_0|<.02,\ 2\le\lambda<10\). On \(2.07\le r\le25\) use \(|s|<3,\ |s'|<1,\ |\phi|<310,\ |r\phi'|<15000,\ |\partial_L(r\phi')|<8,\ J_3<2\cdot10^4\). Hence the derivatives of the added term in L and T are below \(10^9\) in modulus on the approximation neighborhood; the error fits the existing \(10^{-6}\) reserve. With G86's degree 96 and 4 downward check, G093-chi5-ranks-19-22-replay.out gives \(B_i(Jv)>.000018 B_i(J)\) and normalized retained angular coefficients above \(10^{-5}\) in at most eight bisections on all eighteen rows. This yields the strict contradiction as in G86.

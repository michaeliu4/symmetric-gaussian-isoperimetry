# G104. Effective ranks 29–35 on the seventh contact arc

Under the [G101 aperture](G101-CHI7-PROSPECTIVE-CONTACT-AND-PRESSURE-APERTURE.md), with the endpoint now supplied by S107, only the indicated compact convex contacts are excluded. The comparison is the same as [G103](G103-CHI7-CONTACT-EXCLUSION-RANKS-THIRTY-SIX-TO-FORTY.md); [R117–119](R117-119-CHI7-SUPPORT-AND-CURVATURE-APERTURE.md) supply all aperture inputs.

## G104. Ranks 29–35

All seven ranks are excluded under the same G101 hypotheses as G103. Use exactly the same comparison (including mass interval and pressure sign, angular parameters, support test and G90 price), now with the angular vector allowed to vary by row. The finite arithmetic check is substantial. The only changed inputs are as follows:

    n    successive pressure boundaries                      R
    29   .3195  .33 .335 .34 .345 .35 .3652                  33.9
    30   .31836 .33 .335 .34 .35 .3593                       34.6
    31   .31727 .32 .325 .33 .34 .35 .3536                   35.3
    32   .31623 .33 .34 .3482                                36
    33   .31524 .32 .325 .33 .343                            36.6
    34   .3143  .33 .3381                                    37.3
    35   .31339 .33 .3334                                    37.9

Use R117, R118 at the next upper centigrid pressure inclusive, and for \(C_*\) the better of R119 (next upper centigrid) and R119a (largest listed admissible lower pressure). R119's hypothesis holds as the branch hazard is increasing from \(>1.2913448\) by G101. The 54 scaled entries have modulus \(\le 2.9\). For the new angular fields use coefficient absolute sums on \(|s|\le3.25\); the bounds are
\[
 |\phi|<181,\quad |r\phi'|<750,\quad |\Psi|<.32,\quad
 |\Psi'|<.39,\quad |\psi|<.026,\quad |\psi'|<.021,\quad
 .10\le \theta <1.55,\quad 1<\lambda/(\lambda-1)<1.47.
\]
For instance angular polynomial parts have absolute sum below 179 and r-times-derivative below 550, with \(|c_W|<.694, |c_L|<.031\) on W and L. Consequently \(|a|<81000,\ |c|<38,\ J_3<85000\) in V69's notation; \(a,c,r\phi'\) have L or T partial derivatives below \(2,.006,54\). In the quadratic penalty the derivative of \(u a^2 +2t ac +t(u+J_3)c^2\) is thus below \(10^8\) and that of \(J_3(r\phi')^2/(4(n+2))\) below \(6\cdot10^7\); v and its first two derivatives are again below \(10^4\). The same \(10^{10}\) final derivative bound and \(10^{-6}\) transfer subtraction work.

The replay [G104 exact replay](G104-chi7-ranks-29-35-replay.py) and [output](G104-chi7-ranks-29-35-replay.out) uses 28 rows in table order. Minimum degree-16 spectral coefficient exceeds \(1.87\cdot10^{-7}\), feasibility margin exceeds \(9\cdot10^{-9}\), \(B_i(Jv)>.000018 B_i(J)\), and all normalized support coefficients exceed \(10^{-5}\) by depth eleven. Thus each row contradicts the necessary integrated sign. Only the stated ranks follow here.

**Internal check:** the coordinator independently parsed and checked all 28 pressure coverages (including the ordinary cap), support bounds, curvature caps, and absolute angular inputs with the [exact preflight](G104-chi7-input-check.py). All 28 support and spectral output rows also matched the independent coordinator rerun exactly.

## G106. Finish the seventh-phase higher-rank tests

This concerns the actual G101 contacts (including possible nonround lower-knot winners) with free-line stability as in G105. The following excludes ranks **15 and 17–28**. Thus G103–106 together exclude every rank 14–40 within that aperture. This is **not** an all-rank argument: the analytic mechanism is common, the scalar data are rank- and interval-dependent. No pressure upper bound other than G101 and its cited inputs is used.

Apply G105 verbatim. Use R117–119a, with R118 at the upper centigrid entry (or .411 at .41034), and the minimum of R119 at that same heading and R119a with lower pressure rounded down to the largest admissible tabulated entry. All h and \(C_*\) are explicitly included in the rows.

    n    successive pressure boundaries              R
    15   .34574 .36 .38 .40 .41034                    22.8
    17   .34011 .36 .38 .40 .41034                    24.6
    18   .33764 .36 .38 .40 .41034                    25.5
    19   .33537 .35 .36 .37 .39 .41034                26.3
    20   .33327 .35 .36 .37 .39 .41034                27.2
    21   .33132 .35 .36 .37 .39 .41034                28
    22   .32951 .35 .36 .37 .39 .41034                28.8
    23   .32781 .34 .35 .37 .39 .4083                 29.5
    24   .32621 .34 .35 .37 .40                       30.3
    25   .32471 .34 .35 .37 .3923                     31.1
    26   .32330 .34 .35 .36 .385                      31.8
    27   .32196 .34 .36 .378                          32.5
    28   .32070 .33 .34 .36 .3714                     33.2

For explicit sensitivity control, all 54 scaled entries have modulus \(\le2.9\), with \(.1\le\theta\le1.8,\ |w_1|<.0033\). In the angular data \(|c_W|<.59,\ |c_L|<.028,\ |\alpha|<.56,\ |c_*|<.85,\ \lambda/(\lambda-1)<1.32\). On \(1.96\le u\le r\le33.2\), the same absolute-sum test as G105 (length .25 from 1.95) for the polynomial parts independent of w gives
\[
 (117,.70,.12),\quad (22,.18,.25)
\]
as upper bounds for magnitudes and radial derivatives. For the coefficients multiplying w the corresponding bounds are
\[
 (2.82,.056,.05),\quad (4.6,.11,.11).
\]
Consequently \(|\psi|<1.78,\ |\psi_r|<4,\ |\psi_u|<.05\), \(|\mathcal D|<1.6\cdot10^8\),
\(|\partial_{L,T}\mathcal D|/u<8.5\), \(|\phi_r+rKH\phi_u|<3400\), \(|\partial_{L,T}\phi_r|<1.7\). The L or T derivative of the angular divergence square including all multipliers is thus below \(6\cdot10^9\), and the gradient-square derivative is below \(2\cdot10^8\). As before \(|v|,|v'|,|v''|<10^4\), whence the complete test has either derivative below \(10^{10}\), enough for the same \(10^{-6}\) subtraction.

The exact algorithm is unchanged from G105; companions [G106A](G106A-chi7-replay.py) (15,17–20), [G106B](G106B-chi7-replay.py) (21–24), [G106C](G106C-chi7-replay.py) (25–28), and corresponding output files record the data and signs. All 56 rows passed: spectral minimum \(>1.91\cdot10^{-6}\), feasibility margin \(>9\cdot10^{-9}\), \(B_i(Jv)>.000018 B_i(J)\) for \(J=(r+4)^{20}\), normalized angular minimum \(>10^{-5}\), depth at most nine. This contradicts the necessary integrated comparison in every row, concluding the stated exclusion. The rational sign checks in G103–106 remain a computational component; there is no claim of a calculation-free proof.

**Independent internal audit.** The coordinator exactly reran 22+19+15 pressure/angle blocks and matched every numerical row and sign to the author's output. The [preflight](G106-chi7-exact-aperture-preflight.py) independently validates every pressure coverage, support floor and curvature cap, plus the absolute coefficient sensitivity estimates. Rank separately checked the case ranges and sensitivity; Geometry rechecked the admissibility of the padded free-line test at the actual dimension-free last contact and the lower-knot equality competitors. This scope is not transferred to arbitrary prescribed-dimensional stationary cores.

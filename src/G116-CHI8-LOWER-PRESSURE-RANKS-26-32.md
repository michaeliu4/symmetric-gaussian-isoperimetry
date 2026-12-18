# G116. Completing ranks 26–32 below pressure .34

Use G108's eighth-phase hypotheses, including free-line stability of the actual dimension-free minimizer (also for the nonround lower-knot case). G115 covers the portion \(b\ge.34\); here we exclude the rest. All arithmetic uses the same argument, with G111–112 paying for angular anisotropy when the support is small. This is not a conclusion about isolated prescribed-ambient minima.

    n       lower pressure      circumradius cap
    26         .30631                33.6
    27         .30499                34.4
    28         .30373                35.1
    29         .30254                35.9
    30         .30141                36.6
    31         .30033                37.3
    32         .29931                38.0

The two columns are from R121. From the indicated lower pressure cut at .31, .315, .32, .325, .33, .34 in each rank; rank 32 alone has one additional cut at .305. The R129c supports at the successive upper endpoints .305, .310, .315, .320, .325, .330, .340 are \(2.67,2.63,2.60,2.56,2.52,2.48,2.41\); indeed the lower pressure is above .297 and the circumradius cap below 39.4. For \(C_*\), take the smaller of R123 at the first centigrid heading at least \(b_1\) and R123a at the last tabulated pressure at most \(b_0\), so \(3-Eq\le C_*\).

In G105/G108 replace only the scalar spectral price by (111.2) with G112. Use \(R=U_*\) as the bound on the **mean** support, \(A\) from G112, \(k=.0026,\ a_0=\lfloor 10(A-.31)\rfloor/10\). The code checks \(h\ge R/3,\ h>b_1,\ h<a_0<A\le R,\ C_*\in[2,3]\) and verifies (112.1) by degree-10 Bernstein coefficients on the eight equal subdivisions of \([h,a_0]\). It also checks the corrected feasibility sign \(C+\Lambda b_1(d+(R+b_1)^2)/(4n)\ge0\). In the cleared radial test this changes the centered quadratic coefficient as in (111.2) and adds
\[
 -C r^3(r+4)^{20}\left[1+\frac{k(a_0-u)(R-u)^2}{b_1}\right]
\]
to the coefficient of the density L, just as in G112. No further angular correction is used. This term is independent of the varying pressure inside a row. It respects the degree bounds for interpolation and midpoint conversion. All knot and mass conventions are those of G107.

The 54 scaled entries have modulus at most 2.9. The six absolute power sums and their s derivatives are jointly bounded by \((360,1.22,.214,3.47,.037,.0073)\); \(|c_W|<.605,\ |c_L|<.031,\ |c_*|<.424,\ |\alpha|<.405,\ \lambda/(\lambda-1)<1.365,\ \theta<1.716\). Thus the sensitivity check of G108 applies. In particular \(2.41\le u\le38,\ 0<R,U_c<7,\ |a_0-u|/u<2\) give
\(k|a_0-u|(R-u)^2/(b_1u)<26\);
the centered quadratic inside C's parentheses has modulus below 780 and \(1/u<.42\), well inside the same derivative budget for the nondifferentiated L term.

The companions geometry-G116A.py (ranks 31–32, 13 rows), geometry-G116B.py (28–30, 18 rows) and geometry-G116C.py (26–27, 12 rows), with respective .out logs, use G114's midpoint transform. Throughout, the spectral minimum exceeds \(1.79\cdot10^{-6}\), feasibility slack \(9\cdot10^{-9}\), \(B_i(Jv)>.000018 B_i(J)\), and normalized angular signs \(>10^{-5}\) by depth five. Hence the same integrated contradiction as G108 applies. These are finite exact arithmetic checks on auxiliary witnesses, not a rank-free analytic argument.

**Independent replay.** The coordinator checked all 43 pressure intervals, R129c support choices, curvature caps, angular/sensitivity bounds and the eight-subinterval low-support hinge signs using a separate exact input check. All 43 complete sign outputs matched bit for bit in independently run row-split processes. Together with G115 this exhausts ranks 26–32 in the stated dimension-free contact aperture.

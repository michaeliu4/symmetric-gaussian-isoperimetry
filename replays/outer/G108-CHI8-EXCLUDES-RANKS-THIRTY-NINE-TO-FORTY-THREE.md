# G108. Eighth-branch support-defect test and an absolute transfer bound

Under G107's prospective assumptions and free-line minimality, effective ranks **39–43 are excluded**. This concerns dimension-free contact winners, not isolated minima in a prescribed dimension. Apply G105 exactly as in G106 with branch constants replaced by G107's. The pressure rows and R121 radius caps are

    n     pressure boundaries                     R
    39    .29324 .30 .31 .31623                    42.8
    40    .29251 .30 .31 .31235                    43.4
    41    .29180 .30 .30861                        44.1
    42    .29111 .30 .30500                        44.7
    43    .29045 .30 .30152                        45.3

Read h from R122 at the first upper centigrid endpoint, and take the minimum of R123 at that endpoint and R123a at the largest tabulated pressure not exceeding the row's lower endpoint. As before \(C_*\ge 3-Eq\). Keep all G105 conventions for entries and denominators. Geometry-G108.py and .out give degree-16 spectral coefficients above \(1.22\cdot10^{-6}\), feasibility slack above \(9\cdot10^{-9}\), \(B_i(Jv)>.000019 B_i(J)\), and normalized angular comparison above \(10^{-5}\) at depth at most four. Thus each row contradicts the same integrated sign.

Here is a reusable sensitivity check for this test on \(15\le n\le47,\ 2.05\le u\le r\le47.7\). Suppose the 54 scaled entries have modulus at most 3 (excluding no multiplier), \(1<\lambda/(\lambda-1)<3,\ |c_W|\le1,\ |c_L|\le.04,\ |c_*|\le4,\ |\alpha|\le1.25\). At \(|s|\le3.35\), assume absolute sums of coefficients times powers, for each polynomial and its s derivative, at most
\[
 (1000,10,1,20,1,.2)
\]
in G105 row order (six polynomials before tapers). Here they are below \((509,1.8,.31,5.06,.05,.027)\), with all other bounds met. Use \(|rs'|<2.13,\ \tau<1.41,\ r\tau^2\le4.52\). The powers of \(\tau\) absorb the largest radial growth: \(r^4|\psi|<10^4,\ r^5|\psi_r|<1.1\cdot10^5,\ r^6|\psi_u|<7.6\cdot10^4\). Hence \(|\phi|<1200,\ |\Psi|<20,\ |\phi_r+rKH\phi_u|<2500,\ |\mathcal D|<1.3\cdot10^6\). For L or T partial derivatives, \(|\partial\mathcal D|/u<65\), \(|\partial\phi_r|<8\), using \(\partial_r W=L/r,\ \partial_r L=(n-t)L/r\) in the formula. Thus the divergence-square derivative after multiplication is below \(2\cdot10^9\), and the gradient-square derivative below \(5\cdot10^9\), by \(tG\le47.7^4,\ u\ge2.05,\ \theta\le3\). The other terms have combined derivative below \(10^{10}\) by substitution (\(|v|,|v'|,|v''|<10^4\); use the same bound \(U_*\le7, 3\le U_c\le7\) on row centers). This proves a \(2\cdot10^{10}\) individual derivative upper bound; hence G107's two \(10^{-17}\) data errors are paid by the unchanged \(10^{-6}\) subtraction. These are finite scalar sign checks, not an unrestricted geometric rigidity argument.

**Independent replay.** The coordinator independently matched the exact row pressure divisions, exterior support floors and complementary curvature caps, and bounded the angular field coefficient/derivative sums. Replaying all twelve rational sign strips reproduced the author's output bit for bit (including the degree-16 price checks and all radial support/angular signs). The transfer uses the separately checked R121–123a χ8 contact aperture, the earlier G105/G106 geometry, and G107's Taylor bounds. This excludes ranks 39–43 only in the true dimension-free eighth-branch contact setup; ranks 15–38 are not settled by this note.

# V81. The eighth branch: exclusion of compact contact ranks 15–20

**Restricted result.** Take the G101 last-contact hypotheses in G107's eighth-branch aperture, including a smooth compact convex centrally symmetric essential-rank core, \(H=u-b,\ P=j_8(m),\ \tau_{89}\le m\le\tau_{78},\ 0<b\le b_8(m)\), ordinary stability, and stability after padding with a free Gaussian line. This last hypothesis holds for a dimension-free winner, but is not automatic at a fixed-ambient minimizer. The lower-knot nonround case uses the same aperture. Such a core **cannot have rank \(15\le n\le20\)**. This does not decide the other ranks or prove an unrestricted Gaussian profile. The proof applies the geometric normal-defect test G105 (V71, V69, V67), retaining both normal and angular variation hedge terms. It uses a substantial finite rational scalar sign certificate.

Use G107's exact mass/pressure bounds:
\(m_0=.56917072,\ p_0=.55163529,\ W=F_n(r)-m_0,\ \omega=m-m_0,\)
\(P\le p_\omega=p_0-.36251478\omega-1.5\omega^2,\ \omega_0=\max(0,.29(b_0-.36251480))\le\omega\le .005124\).
Use exactly G105's \(\mathcal G,\mathcal D,\mathcal D_*\) with this substitution, \(e=.20,\zeta=.4,\mu=.35\), and the added drift terms
\[
 L\,w_0\{G-d(1-bu/2)\}+L\,w_1 uG(2KH-b).
\]
The second is an application of the odd \(ux\) test after free padding: \(J_1(ux)=(2A-bI)X\). The first is S71. The other radial terms and price come from V69 §§2–3 (replace \(p_0\) and e and restore the exact angular metric, replacing the earlier reciprocal majorant by G105's formula). In particular the affine bound \(q\ge H^2\ell\), \(\ell=\max(1/d,(1-2K)/(d-1))\), and separate concavity of the angular contributions in K and b imply the same three-vertex, four-corner check. The corrected comparison is
\[
 Q_K-u(k+L\ell v)(b_1-b_0)^2/4
   -3u(.005124-\omega_0)^2/8-10^{-6}>0,
\]
with \(Q_K\) including both added terms. Since \(\theta\ge0\), the second-order coefficient of \(\omega^2\) is at most \(1.5u\); bilinear pressure–mass terms need no correction. This positivity contradicts the nonpositive integral of the actual comparison divided by L. No line-padding hypothesis is dropped.

**Apertures.** The following pressure boundaries are consecutive in each row. Upper radius by R121. Full row parameters h and \(C_*\) are the fourth and sixth entries in each replay witness, respectively.

    n    successive pressure boundaries                                   radius
    15   .32858 .35 .36 .37 .38                                             23.9
    16   .32565 .34 .35 .36 .37 .38                                         24.9
    17   .32299 .34 .35 .36 .37 .38                                         25.9
    18   .32054 .33 .34 .345 .35 .36 .37 .38                                26.8
    19   .31829 .33 .335 .34 .345 .35 .355 .36 .37 .38                       27.7
    20   .31621 .33 .335 .34 .345 .35 .355 .36 .37 .38                       28.6

R122 gives \(h=2.46,2.36,2.30,2.22,2.13,2.05\) through .33 to .38 in steps of .01. On ranks 17–20, R129 and R129a permit \(h=2.42,2.39,2.35,2.32,2.28,2.24\) through .335 to .36 in steps of .005; here the common lower pressure .315 and upper radius 28.6 hold. We may use any smaller applicable h. For \(3-Eq\le C_*\) use R123 at the upper pressure, with the following seven replacements. Keep the actual divisor \(Q_n(r)\) in R123 rather than weakening to .120, \(r\) rounded upward as in R123. Here are \(n,b_1,C_*\), then a strict upper bound for the actual expression \(3-d/r^2+(1/1.2804034-I_n(r))/Q_n(r)\):

    18 .345 2.152 2.151361
    19 .335 2.125 2.124042
    19 .345 2.156 2.155454
    19 .355 2.188 2.187183
    20 .335 2.128 2.127913
    20 .340 2.144 2.143522
    20 .345 2.160 2.159208

[V81C](V81C-chi8-exact-spectral-endpoints.py) reproduces these values by directed rational sums as in R123; each \(Q_n>.130\). The tangent center bound \(U_*\), the price range \(D\ge m_n\), and the denominator \((C_*-2)/b_0\) are checked as in G105 and V67.

**Arithmetic and transfer.** [V81A](V81A-chi8-ranks-15-18-replay.py) (15–18) and [V81B](V81B-chi8-ranks-19-20-replay.py) (19–20) carry the 39 exact witnesses in G105's row order, with 33 angular entries and the 54 scaled integers in units of \(10^{-14}\). Pass an optional list of ranks to either script to restrict the replay. The same degree-16 spectral check, degree-96-by-eight angular check, radial half-cells, signed Lagrange rounding correction and downward de Casteljau subdivision as G105 apply. Clear by \(u r^3 (r+4)^{20}\); each j-sample at \(u=h+j(r-h)\) is divided coefficientwise by the radial Bernstein coefficients of \(r^4(r+4)^{20}\) before the directed interpolation. The comparison uses the entire support interval, not only the nine samples. The standard analytic transfer in G107 gives errors \(<10^{-17}\) on L and the tail \(T=1-F_n\) for all ranks used here, including the tail set to zero on \(r\ge14.5\). The rounding of \(\sqrt{2/\pi}\) contributes \(<10^{-24}\) here since \(\alpha_n 14^n<10^{19}\) for \(15\le n\le20\). Alternating-series seed arithmetic and the order-32 Cauchy remainder are unchanged.

For a direct sensitivity check, the row coefficients satisfy
\[
 |c_W|<.60,\ |c_L|<.03,\ |\alpha|<.38,\ |c_*|<.08,\quad
 \lambda/(\lambda-1)<1.30,\quad \max_i|p_i|10^{-14}<1.6 .
\]
In the angular triples \((\phi,\Psi,\psi)\), the parts independent of \(w=r-u\) and omitting L,W are bounded by \((52,.39,.066)\), their derivatives by \((10,.11,.15)\); the w coefficients by \((1.1,.022,.008)\), their derivatives by \((1.72,.038,.016)\). These follow from absolute sums in \(s=4(r-4.5)/(r+4)\) and the G105 tapers: on intervals of length .25 starting at 2 use \(|s|\) at the worse endpoint and \(\tau,s'\) at the left endpoint. Thus with \(2\le u\le r\le29,\ L\le4,\ |W|\le1\), we have
\[
 |\mathcal D|/u<6\cdot10^6,\quad |\partial_{L,T}\mathcal D|/u<6,\quad
 |\phi_r+rKH\phi_u|<1200,\quad |\partial_{L,T}\phi_r|<15 .
\]
For example \(|\psi|\le.30,\ |\psi_r|<.63,\ |\psi_u|\le .008\), and only \(\phi,f\) contribute to the L or T derivative of \(\mathcal D\). The other angular gradient cost \(\mathcal G(\Psi_r-u\psi,\Psi_u)\) is independent of both data. The remaining L dependence in the radial terms is explicit, with \(|v|,|v'|,|v''|<10^4\) by the coefficient bounds. Substitution bounds each full derivative by \(3\cdot10^{10}\), paid for by \(10^{-6}\).

**Author replay.** V81.out is sorted by rank then lower pressure. The spectral minimum exceeds \(1.87\cdot10^{-6}\), feasibility slack \(>9\cdot10^{-9}\), normalized v coefficients \(>.000018\), and normalized corrected signs \(>10^{-5}\) at depth at most six. In each displayed triple of minima the first is the unrestrained signed drift field, not a positivity test. This is an exact certificate for the restricted exclusion only.

**Independent replay.** The coordinator validated all 39 exact contiguous pressure rows, the cited short-support and integrated spectral choices, and the polynomial/derivative size bands. Replaying every exact sign row in six rank groups reproduced all 78 author output lines bit for bit. The seven sharper spectral endpoints were independently checked by directed rational sums, and Rank independently checked the same apertures using the full Jensen moment denominator. See also [R129–129b](RANK-R129-129B-TIGHTENED-SHORT-SUPPORT-ROWS.md).

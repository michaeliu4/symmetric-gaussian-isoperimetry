# G105. Free-line geometry excludes effective ranks fourteen and sixteen

The comparison applies to genuine dimension-free contacts in the [G101 aperture](G101-CHI7-PROSPECTIVE-CONTACT-AND-PRESSURE-APERTURE.md). Its use of a free Gaussian line is essential to the motion term and is not a fixed-ambient minimizer test.

## G105. Taper the angular compensator in the *normal defect* and test the odd tilt

**Scope.** In the G101 seventh phase aperture, assume the core remains a minimizer after free Gaussian padding. This holds for a genuine dimension-free winner (including the last-contact and nonround lower-knot winners) by product invariance, but is **not** an assumption one may drop for an arbitrary fixed-ambient minimizer. Effective ranks **14 and 16** are excluded. G106 will use this method further. As before the structural argument has a substantial finite rational sign check.

**The two-sided correction.** Work in V69 notation with G103's branch constants, \(e=.20,\zeta=.4,\mu=.35\). Use G104's input rule for \(h,C_*,R\). Write \(s=4(r-4.5)/(r+4),\ \tau=1-s/4=8.5/(r+4),\ w=r-u\). The support defect w is small at a radially normal point even when the absolute radius is badly displaced; this is why the new gauge uses w rather than the displacement from one prescribed sphere. For any polynomial of the indicated degree in s write \(P_j\); repetitions denote independent polynomials. With \(P_5^\circ\) a polynomial of degree at most five with no constant, take
\[
 \phi=c_W W+c_L L+P_6+w\tau^3 P_3,\qquad
 \Psi=P_5^\circ+w\tau^4 P_3,\qquad
 \psi=\tau^4 P_4+w\tau^6 P_3 .
\]
These tapers suppress the much larger angular cost of the farthest rays. Use V71's notation
\[
 \mathcal G(p,z)=tG[(p+rKHz)^2+u^2H^2 K(1-K)z^2],\quad
 \mathcal D=u(\phi-c_*-\alpha f+2n\Psi+r\psi(du-tH))
           +G(2r\psi+t\psi_r+r^3KH\psi_u).
\]
Here \(f=(1-b\zeta)(W-L/n+p_0 e)-\zeta Lt/(nu)\), and subscripts on the three angular fields denote partial derivatives in independent r,u. Replace only V69's angular term by
\[
 \mathcal D_*=\theta\left[u(2\phi(W-\omega)-(W-\omega)^2)-
 \frac{\mathcal G(\phi_r,\phi_u)}{4(n+2)u}-
 \frac{(n+4)\lambda}{2(n+2)(\lambda-1)u}
 \left\{\frac{\mathcal D^2}{1-\mu}
       +\frac{2n}{\mu}\mathcal G(\Psi_r-u\psi,\Psi_u)\right\}\right]
 -L\mathcal B(u).
\]
As in V69, \(\Lambda=\theta\lambda\alpha^2p_0(n+4)/(4n)\) for the row price. V71 applies without knot anchoring, so \(E[\mathcal D_*/L]\le0\) at the actual K. This formula uses the exact reciprocal \(1/u\), not the old \(J_3\) majorant.

Add to \(Q_K\) of V69 §3, in addition to S71's \(L w_0[G-d(1-bu/2)]\), the term
\[
 L w_1 uG(2KH-b),\qquad w_0,w_1\ge0 .
\]
Indeed for \(J_1=D_\Sigma+q\), where \(D_\Sigma=\Delta_\Sigma-X\cdot\nabla_\Sigma\), one has \(J_1(ux)=(2A-bI)X\) by the product rule. Test the normally moving surface after padding by one free coordinate y with the even mean-zero vector \(yux\); the y energy cancels the 1 in ordinary stability, giving \(E[uG(2KH-b)]\le0\). An even cutoff in y followed by a limit is harmless. This term penalizes tilted rays with excessive normal curvature.

The costs subtracted in \(\mathcal D_*\) are separately convex in K and b by V71. The integration comparison therefore survives the same three K vertices as in G103, with \(\ell=\max(1/d,(1-2K)/(d-1))\). The pressure and mass corrections are unchanged. At each K and the four corners test
\[
 Q_K-u(k+L\ell v)(b_1-b_0)^2/4
   -3u(.006425-\omega_0)^2/8-10^{-6}>0
\]
with the stated additions included in \(Q_K\). In particular the product \(u(b-\delta_p)(W-\omega)\) remains bilinear.

**Replay.** Use G103 row format, except that the angular vector now has 33 entries:
\(c_W,c_L\), then ascending powers of \(P_6,P_5^\circ,P_4\) (skip the absent constant of \(P_5^\circ\)), then those of the three cubic fields in order \(\phi,\Psi,\psi\), then \(c_*,\alpha\). The last four scaled entries of the 54-vector are \(k,w_0,w_1,\delta_p\), and the last 9-tuple is unchanged. Take
     
    n    successive pressure boundaries                   R
    14   .349   .38 .39 .40 .41034                        21.8
    16   .34279 .36 .38 .39 .40 .41034                    23.7

All scaled entries are below 1.17 in modulus; \(\lambda/(\lambda-1)<1.21\). For the sensitivity check on \(1.96\le u\le r\le23.7\), the radial polynomial coefficients in \((\phi,\Psi,\psi)\), including the tapers but not the W,L terms, have absolute sums on the s interval below \((33,.32,.05)\) for the terms independent of w, and \((.77,.021,.011)\) for the w coefficients. Their r derivatives are below \((6,.08,.11)\) and \((1.23,.037,.022)\), respectively. One way to check these numbers is to use absolute coefficient sums with \(|s|\) taken at the worse endpoint, \(s'\) and \(\tau\) at the left endpoint, on intervals of length .25 starting at 1.95. Thus \(|\mathcal D|<10^8\), \(|\partial_{L,T}\mathcal D|/u<5\) from \(|c_W|<.57, |c_L|<.033, |\alpha|<.24\), and \(|\phi_r+rKH\phi_u|<600\). Together with \(|v|,|v'|,|v''|<10^4\) this bounds both partial derivatives of the comparison by \(10^{10}\). G103's \(10^{-17}\) data errors are paid for by the displayed subtraction.

Clear by \(u r^3(r+4)^{20}\). The angular fields and their first derivatives have common denominator \((r+4)^{10}\) after multiplying the radial gradient of \(\phi\) by r; the angular divergence square and the gradient squares multiplied by the clearing factor are of r degree at most \(3+2(32+2+10)+2=93\) after \(u=h+j(r-h)\). They have j degree at most eight by V71. On the same radial half-cells as G103 use degree 96. At \(j=0,\ldots,8\), take each radial Bernstein coefficient divided by that of \(r^4(r+4)^{20}\), multiply by \(10^{24}\) and round down. The nine samples give the degree-eight angular Bernstein coefficients on \([0,1]\) by the exact Lagrange matrix; add each matrix row's sum of negative entries before rounding down again. This accounts for both signs in interpolation. The downward de Casteljau test then applies in j, as in G103. [Exact replay](G105-chi7-ranks-14-16-replay.py) and [author output](G105-chi7-ranks-14-16-replay.out) give spectral minimum \(>1.94\cdot10^{-6}\), feasibility margin \(>9\cdot10^{-9}\), \(B_i(Jv)>.000018 B_i(J)\) for \(J=(r+4)^{20}\), normalized angular minimum \(>10^{-5}\), depth at most seven. Thus the two ranks are excluded in the stated scope.

**Internal check:** the coordinator derived the padded $yux$ stability test and its sign, checked its separate pressure/curvature convexity and the mass chord correction, and checked support and curvature aperture links. The coordinator independently reran all nine exact pressure strips and all output rows matched the archive. Rank independently cold-read the geometric interface and row bounds.

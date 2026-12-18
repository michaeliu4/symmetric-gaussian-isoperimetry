# S101. Elimination of ranks seven through nine on the rank-five arc

**Scope.** Use the sharp-contact hypotheses of [G091](G091-CHI5-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md), including smooth compact symmetric convex positive-support core, ordinary even volume stability, stationarity \(H=u-b\), \(m\in[\tau_{56},\tau_{45}]\), \(P=j_5(m)\), \(b\le b_5(m)\) and the G87 lower bounds on \(b\). No such core has effective dimension \(n=7,8,9\). This is not a convexity theorem for generic fixed-ambient minimizers.

**Mechanism.** Use V69 §§1–3, G90–91, with the same simultaneous angular-divergence and degree-two potential gauge R101a. The divergence can cancel the derivative part of the price while the shifted quadratic trace of the support tensor is priced by stationarity and stability (V67). Thus we use only one angular vector per dimension (suggested by Geometry), not even one per pressure. The radial witnesses, however, depend on pressure, and the following auxiliary certificate does involve exact arithmetic.

Use these pressure partition boundaries (all subintervals closed):
    
    n   b0     [additional] ...                         R103 L
    7   .4382     .44 .45 .46 .47 .48 .49 .502          12.5
    8   .4293     .44 .45 .46 .47 .48 .49 .502          13.6
    9   .422  .43 .44 .45 .46 .47 .48 .49 .502          14.6

For right endpoint \(.43,.44,.45,.46,.47\), respectively, R104 yields \(h=2.23,2.15,2.07,1.99,1.91\), using \(P/m\le .92265\). For \([.47,.48],[.48,.49],[.49,.502]\), respectively, use [R110 rows b](R110-CHI5-SHARP-SHORT-SUPPORT.md), \(h=1.905,1.88,1.87\), valid here by (110.1) and the R103 apertures. Use R105b bounds \(C_*\) for \(3-Eq\) from the left pressure; in the merged first \(n=8\) row take the larger \(2.686\) of \(2.686,2.685\) on the two parts separated at .43. No R109 or extra hazard gate is used.

As in G91 use
\[
 \omega=m-.58908949,\quad W=F_n(r)-.58908949,\quad
 p_0=.54352304,\quad p_\omega=p_0-.46360\omega-1.5\omega^2,
 \quad \max(0,.29(b_0-.46361))\le\omega\le .01150.
\]
Then \(P\le p_\omega\). We have \(e=.25,\ \mu=.35,\ \zeta=.4,\ z=3.4\). The spectral scalars \((U_c,U_*,D_0)\) are \((2.6,2.70,.37)\) on the first two rows in rank 7, \((2.5,2.72,.36)\) on the remaining rank-7 rows, \((2.7,2.91,.34)\) for rank 8 and \((2.9,3.10,.32)\) for rank 9. In particular \(D_0U_*\le1\) and \(U_*^2\ge n-1+b_1U_*\). The scalars \(1.5\le\theta<1.538\) are exactly \(1.5\) except on the last rank-7 and last rank-8 rows; the joint expression is concave in \(\omega\), since the coefficient of \(\omega^2\) is \(u(1.5-\theta)\). The negative angular square is concave in \(b\); as in V69, the remaining convex quadratic coefficient \(u(k+L\ell v)\) is paid at each corner by subtracting \(u(k+L\ell v)(b_1-b_0)^2/4\). No sign is imposed on \(b-\delta_p\), a multiplier of the mass equality. Both independent multipliers following \(k\) are zero; \(k\ge0\).

**Exact auxiliary signs.** In the [exact checker](S101-chi5-ranks-7-9-replay.py) retain the G91 row format (21 angular entries in V69 order, 54 entries to be multiplied by \(10^{-14}\) of resulting modulus below \(1.538\), and three spectral scalars plus six spectral knots). Use degree 16 for the spectral prices; for the radial calculation use the same degree-32 Taylor data up to center 13 and zero tails at centers 14 and above as G91, and positive denominator \(r^3(r+4)^{14}\). Indeed \(1.87\le r\le14.6,\ |s|<2.2,\ |s'|<1,\ |rs'|<2.13\). Summing absolute polynomial coefficients with these radii gives, in V69 notation,
\[
 |\phi|<10,\quad |r\phi'|<80,\quad |\Psi|<.1,\quad |\Psi'|<.2,\quad |\psi|<.01,\quad |\psi'|<.02,\quad
 |a|<2000,\quad |c|<10,\quad J_3<5100 .
\]
Consequently the G91 Taylor error budget applies: \(|L|<3,|1-F_n|<1.01\) even along the perturbation, data derivatives of \(a,c\) of modulus below \(2,.02\), respectively, and \(v,v',v''\) bounded by 4000 give data derivatives of the joint corner expression below \(10^9\). The \(10^{-17}\) data errors cost less than the subtraction \(10^{-6}\). After degree-96 Bernstein conversion as in G91 the base and angular pieces are rounded down separately on the \(10^{-24}\) grid and added. It suffices to check their degree-four support ordinates after dyadic subdivision, also rounded down.

Full author and coordinator [independent replay](S101-chi5-ranks-7-9-replay.out): all 22 rows pass; minimum spectral Bernstein coefficient \(>1.45\cdot10^{-6}\), minimum feasibility margin \(>4.99\cdot10^{-7}\), minimum normalized \(v\) ordinate \(>1.96\cdot10^{-5}\), and normalized support ordinates \(>1.002\cdot10^{-5}\) at depth at most seven. The first, signed entry in each bracket measures the unrestricted field \(\eta\), not a required positive quantity. As in V69/G91 strict positivity contradicts the nonpositive integral of the combined expression. The coordinator also checked all six R110 support rows, pressure strip coverage, and the G095/V069 corner and Taylor-error interfaces. This packet uses an appreciable scalar certificate, conditional on the geometric and contact hypotheses above.

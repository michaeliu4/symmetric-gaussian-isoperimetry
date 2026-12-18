# G103. Common angular witness for rank-seven contact ranks thirty-six through forty

The coordinator independently reran the five [exact rows](G103-chi7-ranks-36-40-replay.py), matching the [author output](G103-chi7-ranks-36-40-replay.out). These are sharp-contact exclusions under G101's hypotheses only. The necessary support inputs are verified in [R117–119](R117-119-CHI7-SUPPORT-AND-CURVATURE-APERTURE.md).

## G103. A shared angular witness eliminates ranks 36–40

Under G101's contact hypotheses, including the analogous pressure aperture on nonround lower-knot winners, effective ranks **36 through 40 are excluded**. We use the same support-variance and angular comparison G94 (from V69, R101a, V67) on all five ranks, with **one common angular vector and no subdivision of pressure**. It remains a substantial finite arithmetic test, not yet a conceptual proof for all ranks.

Put \(m_0=.57429374,\ \omega=m-m_0,\ W=F_n(r)-m_0,\ p_0=.54973358,\ p_\omega=p_0-.38866306\omega-1.5\omega^2\). Since \(j_7(m_0)=.54973357835\ldots<p_0,\ .38866306<b_7(m_0)<.38866307,\ 3<-j_7''=(1+6/r_7^2)/j_7<3.4\), we have
\[
 P\le p_\omega,\qquad \omega_0=\max(0,.29(b_0-.38866307))\le\omega\le.006425.
\]
For the first two scalar signs bracket \(F_7^{-1}(m_0)\) between 2.6515178772 and 2.6515178773 using the alternating CDF integral series through indices 139 and 140; the derivative bounds follow from \(2.65<r_7<2.664,\ .54716<j_7<.54974\). The other inputs are G101's contact bounds, R117 for radius, R118 for support and R119a for \(C_*\ge3-Eq\) at the lower pressure.

    n    b₀       b₁     h      R     C*
    36  .31252   .3288  2.64   38.6  2.077
    37  .31169   .3245  2.64   39.2  2.067
    38  .31089   .3203  2.64   39.8  2.060
    39  .31012   .3163  2.72   40.4  2.054
    40  .30937   .3124  2.72   41    2.050

Use exactly G94's fields and signs with these \(p_0,m_0,p_\omega,W\) and \(.006425\) in place of \(.00838\) in the mass interpolation correction. Retain \(\mu=.35,\zeta=.4,e=.20,z=4.4\), G90's supporting price with the center \(U_c\), and the nonnegative S71 scalar w. Rows use G94's order and units; all 54 scaled entries have modulus at most 3. In the spectral test the centigrid insertion still runs from .12 to 2.99. The 21 angular constants and \(\lambda\) are literally identical on these five rows, including the coefficients of the two compensating fields.

For the arithmetic transfer use the G94 test on the radial half-cells, now including Taylor seeds through \(y=14\), setting \(L,T\) equal to zero only from \(y=15\). Uniformly over \(14\le n\le40\), the index-560 alternating seed error before the density prefactor is below \(10^{-182}\) even at \(y=14\), where \(\alpha_n y^n<10^{24}\); all integer seed centers have \(L(y)>10^{-32}\). The global maximum \(L(\sqrt n)<3.56\) and \(L(14.5)<10^{-22}\), so the same degree-32 Cauchy remainder \(3.56e^4\,4^{-33}/(1-1/4)\) gives data errors below \(10^{-17}\). On \(1.96\le r\le41\), \(|s|<3.25,\ |s'|<1,\ |rs'|<2.13\). The shared vector gives
\( |\phi|<40,\ |r\phi'|<150,\ |\Psi|<.33,\ |\Psi'|<.40,\ |\psi|,|\psi'|<.015\)
by coefficient absolute sums; hence \(|a|<60000,\ |c|<28,\ J_3<85000\) in V69's notation. The L or T derivatives of \(a,c,r\phi'\) are below \(2,.01,10\) respectively, and \(v,v',v''\) are below \(10^4\) in modulus. Substituting as in G94 bounds each L or T derivative by \(10^{10}\); the \(10^{-6}\) subtraction therefore suffices.

The exact replay geometry-G103.py, .out gives degree-16 spectral coefficients \(>1.87\cdot10^{-6}\), C feasibility slack \(>9\cdot10^{-9}\), \(B_i(Jv)>.000018 B_i(J)\), normalized angular coefficients \(>10^{-5}\) at depth at most nine. This yields the stated contact contradiction. Nothing about the remaining ranks follows from this test alone.

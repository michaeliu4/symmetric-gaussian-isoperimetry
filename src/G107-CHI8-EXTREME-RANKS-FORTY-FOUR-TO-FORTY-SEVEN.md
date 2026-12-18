## G107. A single angular witness for the extreme pressure ranks

Assume the G101 last-contact mechanism at the next pair of knots, with the R121 aperture: a centrally symmetric smooth compact convex even volume-stable rank-n core, \(H=u-b,\ P=j_8(m),\ \tau_{89}\le m\le\tau_{78}\), \(0<b\le b_8(m)\), with the strict lower pressure bounds there on nonround cases. This also covers nonround lower-knot winners in that aperture, conditional on the phase being proved. **Ranks 44–47 are excluded.** There is no conclusion about other ranks or a full profile from this comparison alone.

Use the G103 comparison (G94, V69, R101a, V67) with exactly the following changes. Write
\[
 m_0=.56917072,\quad \omega=m-m_0,\quad
 W=F_n(r)-m_0,\quad p_0=.55163529,\quad
 p_\omega=p_0-.36251478\omega-1.5\omega^2 .
\]
At \(m_0\), the even-rank CDF formula \(1-F_8(r)=e^{-x}(1+x+x^2/2+x^3/6),\ x=r^2/2\) gives \(2.83321030371<r_8<2.83321030372\), \(P_8<p_0,\ .36251478<b_8<.36251480\), e.g. by alternating degrees 79–80 for the exponential. R121 gives the endpoints. On this interval including \(m_0\) one has \(3<-j_8''=(1+7/r_8^2)/j_8<3.44\) by \(2.83<r_8<2.85,\ .5497<j_8<.55164\). Hence
\[
 P\le p_\omega,\qquad
 \omega_0=\max(0,.29(b_0-.36251480))\le\omega\le .005124 .
\]
In particular use the correction \(3u(.005124-\omega_0)^2/8\) for mass interpolation. The inputs from R121, R122, R123a respectively (upper radius, lower support, curvature price at the lower pressure) are

    n   b₀        b₁        h      R      C*
    44  .28981    .29815    2.70   45.9   2.052
    45  .28919    .29489    2.70   46.5   2.047
    46  .28860    .29173    2.70   47.1   2.044
    47  .28802    .28868    2.78   47.7   2.042

Here and below \(b_1\) need only enclose \(2/\sqrt{n+1}\) if this is below .38. Keep \(e=.20,\mu=.35,\zeta=.4,z=4.4\), the centigrid .12 to 2.99, and all 54 scaled entries of modulus at most 2.9. Across these rows the 21 angular entries and \(\lambda\) are shared without rounding changes.

**Transfer to the scalar sign test.** Keep the integer Taylor centers 2 through 14; at every higher center set \(L,T\) to zero. Uniformly for \(15\le n\le47\) the density maximum \(L(\sqrt n)<3.86,\ L(14.5)<2.68\cdot10^{-20}\), and the tail T beyond 14.5 is smaller than the corresponding L by integrating the logarithmic slope. At seed points \(2\le y\le14\), \(\alpha_n y^n<10^{26}\) for the density constant \(L(r)=\alpha_n r^n e^{-r^2/2}\) and \(L(y)>10^{-32}\); use the parity recurrence \(L_{n+2}(r)=r^2 L_n(r)/n\) and the two mode bounds as in G103. Thus the degree-560 alternating seed bounds and the degree-32 Cauchy remainders with \(4e^4 4^{-33}/(1-1/4)<4\cdot10^{-18}\) still give error below \(10^{-17}\) for L and T. For example on complex circles of radius two, \(|L(z)|\le e^4 L(|z|)\), and T can be bounded by integrating \(-L(z)/z\) vertically from its real-axis value, using \(\rho_n(|z|)<1\).

For these rows \(2.70\le u\le r\le47.7,\ |s|<3.35,\ |s'|<.76,\ |rs'|<2.13\). Absolute coefficient sums give
\[
 |\phi|<26,\ |r\phi'|<100,\quad
 |\Psi|<.35,\ |\Psi'|<.30,\quad |\psi|<.0101,\ |\psi'|<.0063 .
\]
Thus \(|a|<60000,\ |c|<16,\ J_3<110000\) in V69's notation; \(a,c,r\phi'\) have L or T partial derivatives below \(1.1,.0038,10\). With \(\theta<1.4,\ \lambda/(\lambda-1)<1.34\) and \(|v|,|v'|,|v''|<10^4\), substitution gives the same complete derivative bound \(10^{10}\) and the same \(10^{-6}\) subtraction as in G103. The G103 arithmetic transfer otherwise applies without change. In [G107 exact replay](G107-chi8-ranks-44-47-replay.py) and [output](G107-chi8-ranks-44-47-replay.out) the degree-16 spectral signs exceed \(2.8\cdot10^{-7}\), feasibility slack \(>9\cdot10^{-9}\), \(B_i(Jv)>.000018 B_i(J)\), normalized angular signs exceed \(10^{-5}\) by depth twelve. This is a finite rational calculation on the auxiliary witnesses, not yet a calculation-free argument.

**Independent internal check:** the coordinator verified all four R121/R122/R123a aperture rows and the lower-anchor slack, and the independent replay matched every price and angular line exactly. Window-specific contact comparison only.

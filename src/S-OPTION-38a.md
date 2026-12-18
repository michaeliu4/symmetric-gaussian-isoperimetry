# S-OPTION-38a. The skew multiplier may be chosen independently on each radius

**Supplement to S38, no scalar exclusion.** Use the original compact core, and in case there is a continuous range of radii assume it encloses a domain. Use S38 notation and let \(J\) now be any constant skew matrix. The three identities
\[
 E[h(L)X\cdot J\nu]=E[h(L)p X\cdot J\nu]
             =E[h(L)p^2W\cdot J\nu]=0                         \tag{38a.1}
\]
hold **separately for every bounded Borel h**. In particular one may localize the skew-column correction to individual intervals in radius, at no cutoff cost. With \(J=\operatorname{skew}K\) this means independent radial multipliers for the three local quantities
\[
 p^{-1}X\cdot(\Pi P-Y-pN),\quad
 X\cdot(\Pi P-Y-pN),\quad p W\cdot(\Pi P-Y-pN)
\]
by (38.1). This freedom is specific to radius, not arbitrary regions in the two coordinates \(p,L\).

Indeed it suffices to work with smooth h and use uniqueness of signed measures. For \(F=\nu\cdot Jy=-X\cdot J\nu/a\), the **ambient** Gaussian divergence of \(h(L)Jy\) vanishes identically, proving the first relation by the divergence theorem. For any primitive \(\psi'=h\), the **surface** Gaussian divergence of \(\psi(L)\Pi Jy\) is \((b\psi-2ap\psi')F\). Integrate, then use the first relation to get the second. Finally the tangent field \(\Pi JX=a\Pi Jy-pJ\nu\) is perpendicular to \(\nabla L=2aX\); for any smooth \(\psi(L,p)\),
\[
 a^{-1}\operatorname{div}_\gamma(\psi\Pi JX)
   = p^2\psi_p W\cdot JX+
       \psi[(p/\epsilon-3B/2)X-p^2W]\cdot J\nu .
\]
Here \(a^{-1}\operatorname{div}_\gamma(pJ\nu)=p^2 W\cdot J\nu+(B/2-p/\epsilon)X\cdot J\nu\). Taking \(\psi=h(L)\) proves the third.

Two corollaries: \(\operatorname{skew}E[h(L)(\nu/p)y^\top]=\operatorname{skew}E[h(L)(p-1)^2\nu y^\top/p]\) for every radial weight, since \(1/p=2-p+(p-1)^2/p\); and at a fixed radius one may subtract any affine function of p from a multiplier of F. This does not confer the same freedom on the symmetric columns \(K+K^\top\).
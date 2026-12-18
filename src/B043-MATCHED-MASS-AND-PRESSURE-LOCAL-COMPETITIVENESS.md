# B043. Local competitiveness at the sphere's exact mass and pressure, including resonance

This is a geometric local comparison for stationary bodies with both the radius branch's mass and its pressure, not a general neighborhood comparison for arbitrary BV sets. Fix \(n\ge3\), \(d=n-1\), \(R>0\), and \(b=R-d/R\) with \(0\le bR\le2\). A smooth even stationary radial graph of pressure \(H-u=-b\), of Gaussian mass \(F_n(R)\), and sufficiently \(C^1\)-close to the radius-\(R\) sphere, has perimeter at least that sphere's. In fact the excess is bounded below by a positive multiple of the squared angular half-density displacement. This holds at the quadrupole resonance \(bR=2\) as well. Unlike [S051](S051-QUADRATIC-LOCAL-STABILITY-OF-CYLINDERS.md) it assumes stationarity at the same pressure, and does not quantify a basin or localize a generic contact.

Use the [B039](B039-RADIAL-HALF-DENSITY-AND-STEIN-SIGN-REDUCTIONS.md) variable \(X'=\sqrt{\rho_n}/r,\ X(R)=0\), write \(\gamma=u/r,\ \eta=\sqrt{\rho_n}\), and \(M(X)=F_n(r(X))\). Put
\[
 A=-(d-r^2+br)\eta,\quad
 \mathcal D=(d-r^2)\eta(r-u)^2/(2ru),\quad
 V(X)=\int_0^X A(s)\,ds,\quad c_0=X(\sqrt d)\le0 .
\]
B039 gives \(-\operatorname{div}_\sigma(\gamma\nabla_\sigma X)=A-\mathcal D\) and the radial comparison for the adjusted perimeter \(\Delta C=P-P_R+b(m-F_n(R))\). Split the angular weight differently:
\[
 \frac{4\gamma}{1+\gamma}=w(\gamma)+\gamma,\qquad
 w(\gamma)=\frac{\gamma(3-\gamma)}{1+\gamma}.
\]
Pair the pressure equation with \(X-c_0\). Since the sign of \(X-c_0\) is the sign of \(r-\sqrt d\), the term \(-(X-c_0)\mathcal D\) is nonnegative pointwise. Therefore
\[
 4\Delta C\ge E_\sigma[w(\gamma)|\nabla_\sigma X|^2+(X-c_0)A-4V].
\]
No bound on the error \(\mathcal D\) is needed for this inequality.

Mass matching permits subtraction of the zero-average term \(\lambda(M-M(0))\), with \(\lambda=-c_0 A_X(0)/M_X(0)\). Define
\[
 \mathcal J(X)=2n X^2+(X-c_0)A-4V-\lambda(M-M(0)).
\]
Then \(\mathcal J(0)=\mathcal J'(0)=0\); writing \(\delta=2-bR\ge0\),
\[
 \tfrac12\mathcal J''(0)
    =\delta+\frac{-c_0}{2}\left(A_{XX}(0)-A_X(0)\frac{M_{XX}(0)}{M_X(0)}\right)>0 .
\]
Indeed \(A_X(0)=2n-\delta\), \(M_X(0)=R\eta(R)\), \(M_{XX}(0)=R\delta/2\), and the expression in parentheses multiplied by \(\eta(R)\) is
\[
 \delta\,(n-2+2bR+\delta/2)+\tfrac12 bR(3R^2-n-1).
\]
This is positive for \(n\ge3\) and \(0\le bR\le2\); if \(\delta=0\) the second term is positive and \(c_0<0\). Thus the mass-balanced shift supplies a strictly favorable quadratic term even when the unshifted gap \(\delta\) vanishes.

For detail on the mean term, the exact mass constraint \(E_\sigma M(X)=M(0)\) and Taylor's formula give \(|E_\sigma X|\le C E_\sigma X^2\) on a small compact radial neighborhood, because \(M_X(0)>0\). If \(w_0=\inf w(\gamma)\), the ordinary even angular gap \(2n\) gives
\[
 4\Delta C\ge E_\sigma\mathcal J(X)-2n(1-w_0)E_\sigma X^2-2nw_0(E_\sigma X)^2 .
\]
Here \(w_0\to1\) and \((E X)^2=o(E X^2)\) uniformly as the radial graph tends to the sphere in \(C^1\). Thus \(\Delta C\ge c_{\rm loc}E_\sigma X^2\) for some \(c_{\rm loc}>0\). At the same mass this is exactly the claimed perimeter gap.

There is also an exact inward-side sign behind this correction. Regard \(A\) as a function of \(M\), put \(F=d-r^2+br,\ \ell=(d-r^2)/(2r)\). Since \(dM/dr=\rho_n\),
\[
 A_M=-(F'+F\ell)/\eta,\qquad A_{MM}=\{2+F(\ell^2-\ell')\}/\eta^3 .
\]
For \(r\le R\), \(F\ge0\) and \(\ell'<0\), so \(A\) is strictly convex as a function of \(M\) throughout the inward side. Consequently the shifted mass-balanced contribution \(-c_0[A-A_M(M_0)(M-M_0)]\) is nonnegative throughout that side, not just in the Taylor regime. At large r this convexity, the angular control, and exact pressure/mass matching are all separate issues. The argument does not yet give a global obstruction to nonround rank contacts.

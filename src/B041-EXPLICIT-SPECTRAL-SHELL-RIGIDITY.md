# B041. An explicit spectral shell criterion for ordinary radial rigidity

Let a smooth even strictly star-shaped stationary hypersurface in ambient \(\mathbb R^n\) satisfy \(H=u-b\) in the outward convention, \(u=x\cdot\nu>0\). Use \(r=|x|\), \(\gamma=u/r\), \(d=n-1\), and the [half-density equation in B039](B039-RADIAL-HALF-DENSITY-AND-STEIN-SIGN-REDUCTIONS.md):
\[
 X'=\sqrt{\rho_n}/r,\quad A=-(d-r^2+br)\sqrt{\rho_n},\quad
 -\operatorname{div}_\sigma(\gamma\nabla_\sigma X)=A-\mathcal D,\quad
 \mathcal D=(d-r^2)\sqrt{\rho_n}(r-u)^2/(2ru).
\]
Here \(\rho_n\) is the \(\chi_n\) density and \(A\) is the scalar radial force. Let \(\gamma\ge\gamma_0>0\), put \(L=\max(0,\sup A_X)\) over the full radial range, and let
\[
 K=\sup_{\partial K}\frac{|d-r^2|}{2\sqrt{\rho_n(r)}}\frac{1-\gamma}{1+\gamma}.
\]
If
\[
            \frac{L}{2n\gamma_0}+K\,\operatorname{osc} X<1,                 \tag{41.1}
\]
the boundary is an origin-centered sphere. There is no discrete surface enumeration, stability hypothesis or cylindrical classification assumed in (41.1).

Indeed \(|\nabla_\sigma X|^2=\rho_n(1-\gamma^2)/\gamma^2\), so \(|\mathcal D|\le K\gamma|\nabla_\sigma X|^2\), including at \(\gamma=1\) by equality. Pair the equation with \(X-E_\sigma X\). The term with \(A\) is at most \(L\operatorname{Var}_\sigma(X)\), by writing the covariance as half the average of \((A(X)-A(\widetilde X))(X-\widetilde X)\) for independent copies. The even spherical Poincaré gap is \(2n\), hence
\[
 E_\sigma\gamma|\nabla_\sigma X|^2
 \le \left(\frac{L}{2n\gamma_0}+K\operatorname{osc}X\right)
                           E_\sigma\gamma|\nabla_\sigma X|^2 .
\]
The strict coefficient forces constant \(X\), and \(X'>0\) gives constant \(r\).

**Example on the next aperture.** A compact convex rank-seven core with \(b\in[.4103,.4493]\) and its entire radial range in \([2.62,2.70]\) is round by (41.1). Indeed convexity and the inball yield \(u\ge2.62\), hence \(\gamma_0> .97\). On this shell \( .50<\rho_7<.60\): use its monotonicity to the right of \(\sqrt6\) and \(\rho_7(r)=\sqrt{2/\pi}\,r^6e^{-r^2/2}/15\), together with \(e^{3.645}<40\) and \(e^3>20\). The latter elementary exponential signs follow immediately from alternating bounds for the reciprocals or the positive power series with a geometric upper tail. Thus \(K<.014\), \(\operatorname{osc} X<.025\). Also
\[
 A_X=14-\tfrac12(8-r^2)(8-r^2+br)
     \le14-\tfrac12(.71)(.71+.4103\cdot2.62)<13.367 .
\]
Consequently the left side of (41.1) is bounded by \(13.367/13.58+.014\cdot.025<1\).

A nonround rank-seven contact in the [next-knot aperture](G097-CHI6-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md) must therefore exit this shell. The available necessary support and polar bounds do **not** imply the shell constraint. This gives a concrete rigidity target for a pole localization argument, not a new exclusion of the actual rank-seven contacts.

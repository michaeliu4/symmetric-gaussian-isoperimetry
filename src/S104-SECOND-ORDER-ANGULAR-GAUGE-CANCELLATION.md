# S104. Closed-form second-order cancellation in the angular gauge

This structural estimate is separate from any subsequent sign computation. In V69 notation take a smooth strictly star-shaped stationary surface with \(H=u-b,\ t=r^2,\ G=t-u^2,\ d=n-1,\ L=r\rho_n(r)\). Write \(f=(1-b\zeta)F_{n+2}-\zeta Lt/(nu)\), whose degree-two angular projection is exactly the mixed moment from R97. Fix any \(\alpha,\zeta\), and solve the scalar equation
\[
  2r^2\psi'=r(d-4-t)\psi-\alpha\zeta L/n,\qquad \Psi'=r\psi .
\]
For example \(K(r)=r^{(d-4)/2}\exp(-t/4)\) gives
\(\psi=K[C+(\alpha\zeta/2n)\int_r^\infty L(s)/(s^2K(s))\,ds]\). Define
\[
 c=(r(d-t)\psi+\alpha\zeta L/n)/2,\qquad
 \phi=\alpha(1-b\zeta)F_{n+2}-2n\Psi-br^3\psi-2rc .
\]
Then, up to arbitrary additive constants in \(\phi\), the degree-two projection has the estimate
\[
 \|\Pi_2\phi-\alpha\Pi_2 f\|_2
 \le\left(E_\sigma c^2(r-u)^4/u^2\right)^{1/2}
  +\left(2n E_\sigma\,tG\psi^2(r-u)^2/u^2\right)^{1/2}.
\]
In particular the squared mismatch starts with **cubic** rather than linear angular support slack on any compact radial interval away from zero with \(u\) bounded below. There is no pricing or smallness assumption on the anisotropic tensor for this identity.

Indeed \(2r\psi+t\psi'=c-\alpha\zeta L/n\), so by direct substitution the R101a scalar and vector residuals are
\[
 \phi-\alpha f+2n\Psi+\mathcal D\psi
 =-2rc+uc+tc/u = c(r-u)^2/u,\qquad u\psi-\Psi'=-(r-u)\psi .
\]
Apply R101a to a unit degree-two harmonic, using Cauchy separately on the two terms. For computing the remaining slope penalty, the same scalar equation gives
\[
 \phi'=\frac{\alpha L}{n}\left[r-\frac{\zeta}{2}(d-t+br+4)\right]
       -\frac{r\psi}{2}(n+1-t)(n+1-t+br).
\]
At the ordinary pressure sphere \(R^2=d+bR\), this is \(\phi'(R)=\alpha L(R)(R-2\zeta)/n-R\psi(R)(2-bR)\). Thus away from the quadrupole resonance \(bR=2\) the homogeneous constant can impose **any prescribed slope** at that pressure sphere while retaining the cubic squared mismatch above. No assertion that this choice already controls the global radial tails is made.

**Audit and interpretation.** The coordinator checked the ODE, integration factor, both cancellations and the derivative/slope formula directly. Setting (alpha=0) recovers the scalar force-minus-(2nX) of the half-density formulation in [B039](B039-RADIAL-HALF-DENSITY-AND-STEIN-SIGN-REDUCTIONS.md), up to normalization and constants. The identity applies to the search around the [rank-six arc](G097-CHI6-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md) but supplies no new pressure row by itself.

# G078. Exact harmonic normal-flux cancellation for convex Gaussian stationary cores

This is a conceptual angular identity for the higher-rank frontier, not an extension of the proved mass interval. It applies to any compact smooth Gaussian stationary hypersurface in \(\mathbb{R}^n\), \(H=x\cdot\nu-b\), \(H=\operatorname{div}_\Sigma\nu\), with normalized Gaussian boundary expectation \(E\); convexity and even stability are not needed for the flux identity.

## Every homogeneous harmonic degree has one cancellation scale

Take a homogeneous harmonic polynomial \(U_\ell\) of degree \(\ell\ge2\). Let \(c\in\mathbb R\) and \(Y=\nu-cx\) on the boundary. Set
\[
D_{\ell,c}=1-bc+(\ell-1)c^2,\qquad
A=E(\nabla U_\ell\cdot Y),\qquad B=E D^2U_\ell(Y,Y).
\]
Whenever \(D_{\ell,c}\ne0\),
\[
 E\partial_\nu U_\ell=\frac{[1-(\ell-1)c^2]A-cB}{D_{\ell,c}}.
\]
Indeed the surface Gaussian drift of \(U_\ell\) is \(-\ell U_\ell+b\partial_\nu U_\ell-D^2U_\ell(\nu,\nu)\). Integrate this to zero, expand both normal terms using \(\nu=cx+Y\), then use the homogeneous identities \(\nabla U_\ell\cdot x=\ell U_\ell\) and \(D^2U_\ell(x,\cdot)=(\ell-1)\nabla U_\ell\). This gives \(\ell D_{\ell,c} E U_\ell=(b-2c(\ell-1))A-B\). Substitute in \(E\partial_\nu U_\ell=c\ell E U_\ell+A\).

Thus at \(c=1/\sqrt{\ell-1}\) the flux has **no term linear in the normal defect**, exactly, even when the shape is not close to a sphere. Choosing a degree so that \(\sqrt{\ell-1}\) is near the characteristic radius also keeps the quadratic defect small in a nearly round regime. This mechanism is separate from controlling the second harmonic by the shape tensor as in [T093](T093-BALL-ARC-CONTACTS-RANKS-FIVE-TO-SEVEN-AT-0638.md).

For a convex core with radial function \(r(\theta)\), let \(\sigma\) be normalized spherical measure, \(P\) Gaussian perimeter, and \(M_{n,\ell}=E_{\chi_n} r^\ell\). Gaussian integration of \(\operatorname{div}_\gamma\nabla U_\ell=-\ell U_\ell\) across the body gives
\[
 \big\langle\Pi_\ell F_{n+\ell}(r), U_\ell|_{S^{n-1}}\big\rangle_\sigma
 =-\frac{P}{\ell M_{n,\ell}} E\partial_\nu U_\ell .
\]
Here \(F_{n+\ell}\) is the chi cumulative distribution, and \(\Pi_\ell\) is orthogonal projection onto degree \(\ell\). The shift of chi index follows directly from \(s^\ell\rho_n(s)=M_{n,\ell}\rho_{n+\ell}(s)\). It is the precise angular observable that benefits from the cancellation.

## An explicit quartic bound

For \(\ell=4\), \(M_{n,4}=n(n+2)\). Write \(d_4=\binom{n+3}4-\binom{n+1}2\). If \(U_j\) is the homogeneous continuation of a \(\sigma\)-orthonormal basis of quartic harmonics, the addition kernel is
\[
 \sum_j U_j(x)U_j(y)=\frac{d_4}{n^2-1}
 \left[(n+4)(n+2)(x\cdot y)^4
 -6(n+2)(x\cdot y)^2|x|^2|y|^2+3|x|^4|y|^4\right].
\]
For instance this formula follows from rotational invariance, harmonicity, and the value \(d_4\) at unit \(x=y\). Differentiate twice in each variable along \(Y\) and set \(x=y=r\theta\). The resulting sum of squares is \(4d_4 r^4|Y|^4/(n^2-1)\) times the following polynomial in \(z^2\), where \(z=\theta\cdot Y/|Y|\):
\[
 6(n^2+4n+6)+12(2n+3)(n-2)z^2+6n(n-2)z^4 .
\]
All coefficients are nonnegative for \(n\ge2\) and the sum at \(z^2=1\) is \(36(n^2-1)\). Consequently the quadratic flux cancellation at \(c=1/\sqrt3\), assuming \(2-b/\sqrt3>0\), gives
\[
 \big\|\Pi_4 F_{n+4}(r)\big\|_2
 \le\frac{3 c\,P\sqrt{d_4}}{[2-b/\sqrt3]\, n(n+2)}
            E\big[r^2|\nu-cx|^2\big].
\]
The use of the triangle inequality in this final norm bound is not necessarily sharp. An independent missing step is to obtain a sufficiently strong measure or tensor bound on the right and then combine the quartic observable with the other radial weights at the remaining contact ranks 5–9.

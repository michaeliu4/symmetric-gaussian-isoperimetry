# G075. A geometric mass deficit near a same-pressure sphere

**Local statement.** Fix ambient dimension \(n=d+1\ge2\), and a compact positive interval of radii. Let \(K\) be a smooth strictly convex body with Gaussian stationary boundary \(H=u-b\) in the outward convention, and let \(R>0\) solve \(R-d/R=b\). For nonround such bodies sufficiently close in \(C^2\) support function to their same-pressure spheres of radii in the interval, one has
\[
                         \gamma_n(K)<F_n(R).
\]
No stability, central symmetry, contact hypothesis or restriction on the sign of \(b\) is required. The size of the local neighborhood is not quantified, and the assertion is not a global volume comparison.

Write the support function on the unit sphere \(S^d\) as \(h=R(1+v)\), put \(B=\nabla^2 v+vI\) intrinsically, and let \(E\) be normalized spherical area average. For a contradiction to the local claim take a nonround sequence with \(\|v\|_{C^2}\to0\) and \(R\to R_*>0\). The Gauss map places the boundary point at \(R[(1+v)\nu+\nabla v]\); its radius-of-curvature matrix is \(R(I+B)\). Thus
\[
 (\Delta+d+R^2)v=\operatorname{tr}\!\bigl(B^2(I+B)^{-1}\bigr).
 \tag{75.1}
\]
The right side is \(o(\|v\|_{H^2})\) in \(L^2\) because \(B\) is uniformly small. The uniform elliptic estimate for \(\Delta+d+R^2\) with the \(L^2\) norm retained gives \(\|v\|_{H^2}=O(\|v\|_2)\). Averaging (75.1) gives
\[
 E v=\frac{E|B|^2}{d+R^2}+o(\|v\|_2^2).                         \tag{75.2}
\]
After normalization \(f=v/\|v\|_2\) and subselection, \(f\) converges in \(H^2\) to a unit spherical eigenfunction of \(-\Delta\) of eigenvalue \(\lambda=d+R_*^2\); \(L^2\) compactness gives the limit and the elliptic estimate applied to differences upgrades it to \(H^2\). If no such eigenvalue exists there is no nonround sequence. The integrated Bochner identity gives
\[
 \frac{E|B|^2}{\|v\|_2^2}\longrightarrow
                  \lambda^2-(d+1)\lambda+d .                  \tag{75.3}
\]

Interpolate the support functions by \(h_t=R(1+tv)\) for \(t\in[0,1]\), with all curvature matrices positive. The outward normal velocity in Gauss coordinates is \(Rv\). If \(P_R=\rho_n(R)\), the Gaussian volume derivative is
\[
 \frac{d}{dt}\gamma_n(K_t)
 =P_R R\, E\left[v e^{-(|R[(1+tv)\nu+t\nabla v]|^2-R^2)/2}
                  \det(I+tB)\right].
\]
Uniformly along the sequence, expand the weight to first order:
\[
 1+t\{\Delta v+(d-R^2)v\}
    + O_d\bigl(t^2[\,|B|^2+v^2+|\nabla v|^2\,]\bigr).
\]
The constant may depend on the fixed radius interval. After multiplying by \(v\), the integrated error is \(o(\|v\|_2^2)\), by the uniform smallness and \(H^2\) estimate above. Consequently
\[
 \frac{\gamma_n(K)-F_n(R)}{P_R R\,\|v\|_2^2}
 \longrightarrow \frac{\lambda^2-(d+1)\lambda+d}{\lambda}
                  +\frac{d-R_*^2-\lambda}{2}
 =\frac d\lambda-1<0.
\]
This contradicts a nonnegative mass difference and proves the local statement.

With central symmetry, admissible eigenvalues are from even spherical degrees. Under the ordinary pressure cap \(0<b\le2/\sqrt{d+2}\), the first potential resonance is exactly \(R^2=d+2\) (degree two); on closed strict subintervals of the cap no nearby nonround stationary sequence exists at all at fixed rank. At the resonance the above mass deficit is still strict. To use this for a ball-arc contact with exterior hazard near a high-rank cap, one still needs a global or quantitative entry into the \(C^2\) neighborhood. The local conclusion does not assert that an arbitrary stationary convex nonround core has smaller mass.

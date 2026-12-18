# B051. An inverse-free tensor gauge with exact round-cylinder normalization

Let a smooth compact centrally symmetric convex \(K\) be stationary and ordinary even volume-stable in its effective ambient dimension, with \(H=u-b,\ b>0,\ u=x\cdot\nu\). Use the Gaussian boundary probability average \(E\), write \(A\) for the curvature extended by zero in the normal slot and \(q=\mathrm{tr}(A^2)\). Put
\[
 F=A/u+u^{-2}\nu\nu^\top,\quad C=E(uF)/(Eu),\quad p_j=\mathrm{tr}(A^j).
\]
On a centered round cylinder \(F\) is exactly the constant active projection divided by its squared radius. In the stated convex setting,
\[
\begin{split}
 E\,u(2u-b)\|F-C\|_F^2
 &\le b E(p_3-q/u)+4E|\nabla u|^2/u^4
       +2E\sum_i\kappa_i^2(\kappa_i-1/u)^2.                    \tag{51.1}
\end{split}
\]
In particular the same upper bound controls the least-squares normal mismatch \(E u^2 |C\nu-u^{-2}\nu|^2\). It is an ordinary stability result, not a free-line estimate. A shape-dependent circuit from the right side to a strict profile loss is not known.

**Proof.** The even matrix test \(u(F-C)\) is mean zero entrywise. Since \(L u=2u-b\), the ground-state transform yields \(E u(2u-b)\|F-C\|^2\le E u^2 |dF|^2\) with ambient derivatives on matrix entries. In a tangent frame and the normal slot, the three types of differentiated blocks are orthogonal. The tangent differentiation is \(\nabla(A/u)\), the pure normal derivative of \(u^{-2}\) has squared norm \(4|\nabla u|^2/u^6\), and the mixed block is twice the squared norm of \((u^{-2}I-A/u)A\). Thus
\[
 E u^2|dF|^2=E u^2|\nabla(A/u)|^2+4E|\nabla u|^2/u^4+2E\sum_i\kappa_i^2(\kappa_i-1/u)^2.
\]
The weighted intrinsic identity \(\operatorname{div}_\gamma(u^2\nabla(A/u))=b A(I-uA)\) follows from \(D_\gamma A=(1-q)A-bA^2\) and \(D_\gamma u=(1-q)u-b\). Pairing it with \(A/u\) and integrating gives \(E u^2|\nabla(A/u)|^2=bE(p_3-q/u)\) exactly. This proves the displayed estimate. Its least-squares consequence uses \(F\nu=u^{-2}\nu\) and \(u\ge b\).

If the right side of (51.1) vanishes, \(F=C\) is constant, and every unit normal is an eigenvector of \(C\) with eigenvalue \(u^{-2}\). The Gauss map covers the unit sphere on a compact convex smooth full-dimensional body, so the support is constant and the core is a centered sphere. Conversely on a centered sphere every term vanishes. The estimate assumes no inverse-curvature bound, no commuting mean matrices, and no quantitative regularity beyond the stated geometric inputs.

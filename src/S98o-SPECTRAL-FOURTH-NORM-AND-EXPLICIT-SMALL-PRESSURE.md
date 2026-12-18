# S98o. Spectral fourth-norm polarization and direct angular compensation

Replace the threshold of S98n by \(0<b\le10^{-240}\), with the same scope. Keep §§1 and 3–5 of S98n, replacing **only** §2 by this argument, with the same \(\lambda=10^{-40}\). In (n.5) only the probability estimate will be needed, with \(10^{-30}\) replacing \(10^{-390}\); (n.7) holds with \(10^{-38}\) in place of \(10^{-290}\). These are well within all later error budgets: in §3 the squared b-cost of the bounded-strip exceptional part is below \(10^{-26}\mathcal A\), in §4 the gradient error is below \(10^{-37}\mathcal A\), and the §5 exceptional integrals are below \(10^{-25}\mathcal A\). The earlier S98l inputs through (l.6) involve no extreme smallness beyond this new threshold.

## A pressure test adapted to the anisotropy

Use S98n notation, \(J=(\operatorname{tr}A^4)^{1/4},\ m=EJ,\ \omega=\operatorname{tr}A^5/\operatorname{tr}A^4,\ Z=J^2/s^2=\sqrt{x^2+V}\). Then
\[
 J^2(\omega-sx)=\frac{s^3}Z\langle(a-x)^2(a+x)\rangle
     \le 2s^3 V/\sqrt Z,\qquad Z\ge x\ge1/\sqrt d\ge b/2
\]
since every a is bounded by \(\sqrt Z\). Simons and homogeneity give
\(\mathscr D J=(1-q-b\omega)J+\operatorname{Hess}J[\nabla A,\nabla A]\).
By convexity and ordinary stability,
\[
 Q_c(J)+2E(J-mr)^2\le bE J^2\omega-m^2 b/U.                             \tag{o.1}
\]
We show that this right side is at most \(100\sqrt b\,\mathcal A\). First \(m^2\le (8b)^{2/3}\), by \(J^3\le\operatorname{tr}A^3\). The identity \(Es\delta_x=EK/s\) and \(|\operatorname{Cov}(s,\delta_x)|\le48\mathcal A\) by the split at 2 as in S98l (l.7) give \(|E\delta_x|\le 100\mathcal A\), so
\[
 |bE(sx)-b/U|\le 11000\mathcal A
\]
by (n.3). Replacing \(\omega\) by \(sx\) on \(s\le2\) costs at most \(24\sqrt b\,\mathcal A\), and either term \(bJ^2\omega,\ bJ^2sx\) above 2 integrates to at most \(4b\mathcal A\). Finally
\[
 |E[(J^2-m^2)sx]|
 \le 4\operatorname{Var}J + 300\sqrt{\mathcal A\operatorname{Var}J}
                        +20\mathcal A .
\]
Indeed center \(sx\), using \(\operatorname{Var}(sx)\le400\mathcal A\) by (n.3) and comparison with \((Es)(Ex)\); through 2 use \(J+m\le3\), and above use the cubic tail. Use \(\operatorname{Var}J\le 2E(J-mr)^2+2m^2 E(r-1)^2\) in (o.1) and Young with \(300\sqrt{\mathcal A\operatorname{Var}J}\le 22500\mathcal A+\operatorname{Var}J\) to obtain the asserted bound.

Thus \(\operatorname{Var}J\le 10^{-117}\mathcal A\) and \(\Pr(M_*>\lambda/2)\le10^{-30}\mathcal A\), as \(M_*\le J\). Moreover
\[
 |\operatorname{Cov}(q,J)|\le10^{-54}\mathcal A
\]
by polarization \(|Q_c(1,J)|\le\sqrt{Q_c(1)Q_c(J)}\) and (l.5), substituting \(m(X-b/U)\) and using (n.3). Through 2, \(E[|q-Q||J-m|;s\le2]\le10^{-54}\mathcal A\) by the variance of s and Cauchy, since \(|q-Q|\le 3|s-Es|+\operatorname{Var}s\). Above 2 the negative part costs at most \(4m\mathcal A\) by the cubic tail. Hence \(E|q-Q||J-m|\le10^{-53}\mathcal A\).

Use the convex primitive \(G\) with \(G'(t)=\min(t,5)\) on \(t\ge0\), and \(W=JG'(J)\). Then
\[
 0\le E\operatorname{Hess}(G\circ J)[\nabla A,\nabla A]
 = E[(q-1+b\omega)W]\le 10^{-50}\mathcal A.
\]
In fact \(W\le J^2,\ EW\ge m^2\) by the tangent at \(m<1\), and \(W\) is 10-Lipschitz as a function of J. Use (o.1)'s bound, \(X\ge b/U\), and the absolute covariance estimate. The nonsmooth second derivative is harmless by smoothing \(G'\) near 5, using equality in the limit or retaining the inequality for the Hessian on \(s\le4\).

## A general fourth-norm Codazzi estimate

Pointwise on any convex hypersurface where \(s>0\),
\[
 |\nabla A|^2+4\operatorname{Hess}(J^2/2)[\nabla A,\nabla A]\ \ge\
                   3 |\nabla s|^2.                                      \tag{o.2}
\]
For a fixed k let \(T_i=\nabla_k A_{ii}\) in a principal frame and \(u=a_k^2\). In the Hessian of \(J^2/2\), the diagonal block contributes
\(3\sum_i a_i^2 T_i^2/Z-2(\partial_k J)^2\ge\sum_i a_i^2 T_i^2/Z\)
by Cauchy. Codazzi puts a further
\(2(a_i^2+a_i a_k+a_k^2)T_i^2/Z\)
in the off-diagonal pair \(ik,ki\) differentiated along i, for each \(i\ne k\); these are disjoint slots for all k. This follows by the divided difference of the spectral gradient \(\kappa_i^3/J^2\), also at repeated eigenvalues by continuity. Including \(|\nabla A|^2\) and quadrupling the Hessian gives block coefficients at least \(1+4u\) for k and \(3+8u\) for the others since \(Z\le1\). Cauchy's coefficient for \(\partial_k s=\sum a_i T_i\) is therefore bounded by
\[
 \frac u{1+4u}+\frac{1-u}{3+8u}\le\frac13:
\]
the derivative is \((1+4u)^{-2}-11(3+8u)^{-2}<0\). This proves (o.2).

On \(s\le4\) the clipped primitive agrees with \(J^2/2\) up to a constant, so (o.2) and the clipped Hessian estimate imply (n.7) with error \(10^{-38}\mathcal A\), as required. This proof uses no tiny pointwise spectral assumption. The cutoff on b, however, remains very small; (o.2) is the independent geometric estimate.

**Signed extension of (o.2).** No sign of A is actually needed. For any real principal curvatures one has \(a_i^2+a_i a_k+a_k^2\ge3 a_k^2/4\), so the second coefficient becomes \(3+6u\) and the derivative of the Cauchy coefficient becomes \((1+4u)^{-2}-9(3+6u)^{-2}\le0\). Thus (o.2) is a pointwise inequality on arbitrary smooth hypersurfaces with \(s>0\), not a signed version of the pressure conclusion.

**Internal check and application.** Rank independently checked the signed Hessian slot bound and the threshold substitution into S98n. At \(x_*=10^{-245}\), S98m gives \(b<34000 x_*\le10^{-240}\). Hence its dimension-free interval and its prescribed consequence \(N>1+4/(9x_*^2)\) hold for this explicit \(x_*\). The equality reasoning in B054 applies with the same replacement. No local or global profile conclusion for generic moderate pressure follows from the signed Hessian inequality alone.

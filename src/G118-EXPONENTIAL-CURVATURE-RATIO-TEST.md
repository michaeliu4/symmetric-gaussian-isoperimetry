# G118. Exponential curvature-ratio test, without a curvature aperture

In the ordinary even volume-stable setting of G117 let \(b>0,\ u\ge h>0\). For any \(1\le k\le d=n-1\), take the k largest principal curvatures, \(M=\sum_{j\le k}\kappa_j,\ Q_k=\sum_{j\le k}\kappa_j^2\), and set \(r=M/u,\ U=Eu,\ q=|A|^2\). In particular \(r=\kappa_{\max}/u\) is allowed. Fix \(0<c\le(\sqrt2-1)h\), and write
\[
 \lambda=c/b,\qquad F=e^{\lambda r},\qquad Y=(u+c)F,\qquad m=EY .
\]
Then
\[
\begin{aligned}
 &2 E(Y-mu/U)^2+(b/U)m^2+
 c E F^2 [M+u(q-Q_k)+c q]\\
 &\qquad+\lambda^2 E F^2(u^2-2cu-c^2)|\nabla r|^2
 \ \le\ (b+c) E (u+c) F^2 .                                           \tag{118.1}
\end{aligned}
\]
In contrast to shifting a fixed cutoff by a constant, the shift here grows with the exponential itself. Its cross derivative is what cancels the potentially lethal high-curvature term.

**Proof.** By convexity and one-homogeneity of the sum of the top eigenvalues and by the tensor Simons equation \(D A=(1-q)A-b A^2\),
\[
 DM\ge (1-q)M-bQ_k.
\]
This weak inequality is valid at collisions: smooth the convex function on the vector space of symmetric matrices by an orthogonally invariant mollifier. In a normal frame at each point the Hessian contribution is nonnegative, and any limiting gradient is a convex combination of top-k projections, giving the same contractions against A and \(A^2\); local boundedness gives passage to the limit. Equivalently use this mollification throughout the proof before passing to the limit by weak lower semicontinuity. The composed functions converge uniformly, with gradients uniformly bounded on each fixed compact core. From \(Du=(1-q)u-b\) we get
\[
 (D+2\nabla\log u\cdot\nabla)r\ge b(r-Q_k)/u,\qquad
 D(uF)\ge (1-q)uF-bF[1+\lambda(Q_k-r)]+u\lambda^2 F|\nabla r|^2 .
\]
Multiply the latter by \(uF\) and integrate by parts. Now expand the energy of \(Y=uF+cF\); the cross term is
\[
 2cE\nabla(uF)\cdot\nabla F=2cE u|\nabla F|^2-cE F^2[(1-q)u-b].
\]
Altogether
\[
\begin{aligned}
 E[|\nabla Y|^2-(q-1)Y^2]
 &\le E F^2\{bu+c u(Q_k-r)+c(1-q)(u+c)+bc\}\\
 &\quad-\lambda^2 E F^2(u^2-2cu-c^2)|\nabla r|^2 .
\end{aligned}
\]
The braces equal \((b+c)(u+c)-c[M+u(q-Q_k)+c q]\). Ordinary stability on \(Y-mu/U\) bounds the left from below by the first two terms of (118.1), since \(Lu=2u-b\). This proves the claim. The same proof works for any nonnegative convex one-homogeneous spectral function M whose gradient against \(A^2\) is at most q, with \(Q_k\) replaced by that upper contraction (or by q itself).

**Consequence.** Under the probability \(d\mu=u^2\,dE/E u^2\), put
\(Z=(1+c/u)F,\ \theta=(b+c)/(2(h+c))\).
By projection on constants, (118.1) implies
\(\operatorname{Var}_\mu Z\le\theta E_\mu Z^2\).
If \(b<h\), any median \(\rho\) of r for \(\mu\) therefore satisfies
\[
 \mu\{r\ge\rho+t\}\ \le\
 \frac{(1+c/h)^2}{(\sqrt{1-\theta}-\sqrt{\theta})^2}\,e^{-2ct/b},
 \qquad t>0 .
\]
Indeed \(Z\le(1+c/h)e^{\lambda\rho}\) with probability at least one half; its mean can exceed this threshold by at most its standard deviation by the one-sided Chebyshev inequality. For instance \(c=.4h,\ b/h\le.024\) give the simpler upper bound \(7 e^{-.8ht/b}\). This is relative to a median, not an a priori control of the median. It does not give a bound for \(\kappa_{\max}^2/q\) at every point. It requires neither a free line nor a numerical rank cutoff.

**Finite-half specialization (coordinator check).** For \(M=\kappa_{\max}\), write \(\zeta=E\operatorname{tr}(A^3)\). Directly
\[
  E_{\mu}r^2=\frac{E\kappa_{\max}^2}{E u^2}\le\frac{\zeta^{2/3}}{U^2},
\]
so a median is at most \(\sqrt2\zeta^{1/3}/U\). With [B052](B052-CAP-FREE-HALF-CURVATURE-NORM-CONCENTRATION.md) and \(h=\min u>2.72\) from T122, the displayed tail estimate thus applies above the explicit threshold \(\sqrt2(7.7325\,b)^{1/3}/U\). This remains a weighted upper-tail estimate for \(\kappa_{\max}/u\), not a curvature cap or an exclusion.

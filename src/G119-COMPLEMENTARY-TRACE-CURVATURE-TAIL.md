# G119. Passing to the complementary trace removes the exponential shift

Use G118 with \(1\le k<d\), define
\[
 w=(H-M)/u=1-(M+b)/u,\qquad Q_-=q-Q_k,\qquad
 \mathcal L=D+2\nabla\log u\cdot\nabla .
\]
The lower curvature sum \(H-M\) is concave. Because \(D(H-M)\le(1-q)(H-M)-bQ_-\), we get the weak divergence-form supersolution
\[
                     \mathcal L w\le b(w-Q_-)/u .                        \tag{119.1}
\]
In this smooth compact convex setting \(A\ge0,\ w\ge0\); in fact \(w>0\). The strong minimum principle (or weak Harnack for nonnegative weak supersolutions of \(-\mathcal L+b/u\)) implies that any zero gives \(w\equiv0\) on the connected boundary, impossible since at a farthest point all principal curvatures are at least \(1/\max|x|\). The supersolution and positivity hold just as in G118 at eigenvalue collisions. Alternatively, for inverse powers all calculations may be run with \(w+\epsilon\) in place of w, preserving (119.1), and then passed to the limit when \(A>0\). Compactness gives a positive minimum for w on each individual core; no uniform lower bound is asserted.

Write \(d\mu=u^2\,dE/E u^2\) as before. For \(\lambda>0\) put \(F=\exp(\lambda(1-w))\). Test (119.1) with the positive \(u^2\)-weighted multiplier \(F^2\). For \(p>0\) instead put \(F=w^{-p}\) and use the multiplier \(w^{-2p-1}\). The two estimates are
\[
 E u^2|\nabla F|^2\le
 \begin{cases}
  (b\lambda/2)\,E u F^2(w-Q_-), & F=e^{\lambda(1-w)},\\
  [b p^2/(2p+1)]\,E u F^2(1-Q_-/w), & F=w^{-p}.
 \end{cases}                                                          \tag{119.2}
\]
These use only integration by parts. In particular \(E u^2|\nabla\log w|^2\le b E u(1-Q_-/w)\) by \(p\downarrow0\). More generally for \(M=s=|A|\), put \(Q_- = q-\operatorname{tr}(A^3)/s\ge0\). All of the above holds by convexity of s. In this case the logarithmic estimate additionally retains the Simons deficit:
\[
 E u^2 |\nabla\log w|^2
 + E\frac{u^2(|\nabla A|^2-|\nabla s|^2)}{s(H-s)}
 = b E u\left[1-\frac{u(q-\operatorname{tr}(A^3)/s)}{H-s}\right].       \tag{119.3}
\]
Indeed the extra term in \(\mathcal L w\) is exactly \(-(|\nabla A|^2-|\nabla s|^2)/(su)\).

For either F ordinary volume stability on \(u(F-E(uF)/U)\) and \(Lu=2u-b\) give
\[
 (2-b/h)E u^2\operatorname{Var}_\mu(F)
 \le E u(2u-b)(F-E(uF)/U)^2
 \le E u^2|\nabla F|^2.                                           \tag{119.4}
\]
Thus for \(\lambda>0\) or \(p>0\), respectively, define
\[
 \theta_\lambda=\frac{b\lambda}{2(2h-b)},\qquad
 \theta_p=\frac{b p^2}{(2p+1)(2h-b)}.
\]
Assume \(2h>b\) and the chosen \(\theta<1/2\); then \(\operatorname{Var}_\mu F\le \theta E_\mu F^2\). With \(z=1-w,\ z_0\) a median of z under \(\mu\), the same Cantelli argument yields
\[
 \mu\{z\ge z_0+t\}
 \le\frac{1}{(\sqrt{1-\theta}-\sqrt{\theta})^2}
 \begin{cases}
  e^{-2\lambda t},\\
  (1-t/(1-z_0))^{2p}.
 \end{cases}
\]
Take \(0<t<1-z_0\); larger t are impossible. This is a one-sided tail. For example if \(b/h\le.024\), choose either parameter \(3h/(2b)\); then \(\theta\le.75/1.976\), giving in both cases a prefactor below 35 and exponential upper bound \(35e^{-3ht/b}\). The inverse power form is stronger as w tends to zero. To translate this to \(M/u\), any upper median bound for \(M/u\) plus \(b/h\) is an upper median bound for z; e.g. \(z_0\le b/h+(2E M^2/E u^2)^{1/2}\) for a suitable median. No finite-dimensional pointwise aperture or full anti-defect statement follows by this argument alone.

# B069. Cap-free weighted angular energy from the normalized mean curvature

**Status:** analytic lemma, not a comparison or an exclusion of high-angle chambers. Can be used to budget gradation of curvature when a pointwise Schur argument ceases to work.

Let a smooth compact, convex Gaussian stationary hypersurface with \(H=u-b\), \(b>0\), have \(s=|A|>0\). Put \(\alpha=A/s\), \(x=\operatorname{tr}\alpha^3\), \(V=\operatorname{tr}\alpha^4-x^2\), \(h=H/s\), and \(K=|\nabla A|^2-|\nabla s|^2\). Expectations use normalized Gaussian boundary area. For any locally Lipschitz positive \(w=w(x)\),
\[
\begin{split}
 b E[w s^3(x-1/h)]={}& E[w K]
 +E\!\left[s^2 w\left|\nabla\log h-\tfrac12(\log w)'(x)\nabla x\right|^2\right]
 -E\!\left[\tfrac14 s^2 w ((\log w)'(x))^2 |\nabla x|^2\right].       \tag{B069.1}
\end{split}
\]
For nonsmooth or endpoint-singular weights interpret the identity by truncation, with integrability as justified below for the explicit weight.

The proof is exact. In Gaussian drift \(\mathscr D\), the scalar and norm Simons equations are
\[
 \mathscr D H=(1-s^2)H-b s^2,\qquad
 \mathscr D s=(1-s^2)s-b s^2 x+K/s .
\]
The quotient equation for \(h\), using \(\mathscr D^s=\mathscr D+2\nabla\log s\cdot\nabla\), is
\[
 \mathscr D^s\log h=b s(x-1/h)-K/s^2-|\nabla\log h|^2 .
\]
The weighted drift is symmetric under \(s^2\) times Gaussian boundary area. Test it with \(w\) and complete the square to get (B069.1). Also \(h x\ge1\) by Cauchy in the curvature eigenvalues. In a principal frame, \(s\nabla x=3\sum_i(a_i^2-xa_i)D_i\), where \(D_i\) are the diagonal components of \(\nabla A-(\nabla s)\alpha\). Thus \(s^2|\nabla x|^2\le9VK\). Since each \(a_i^3\le x\), one has \(V\le x^{4/3}-x^2\).

In particular for \(0<\eta<1\) and either sign,
\[
 w_\eta(x)=\exp(\pm2\eta\arcsin(x^{1/3})),\qquad
 (1-\eta^2)E[w_\eta K]\le b E[w_\eta s^3(x-1/h)].                  \tag{B069.2}
\]
Indeed \(9 (x^{4/3}-x^2)((\log w_\eta)')^2/4=\eta^2\) on \(0<x<1\). One can first freeze the weight at \(x=1-\epsilon\) and then take \(\epsilon\downarrow0\); the bound by \(K\) covers the last term and Cauchy covers the cross term. At \(x=1\), \(\nabla x=0\) and the frozen derivative is zero. The lower endpoint poses no singularity in a fixed finite dimension as \(x\ge1/\sqrt{\dim\partial E}\) by the power-mean inequality.

**General form:** a Lipschitz function of \(2\arcsin(x^{1/3})\) with Lipschitz norm at most \(\eta\) can replace \(\log w_\eta\). Thus the same budget holds for a capped or one-sided profile in the angular variable. The weight ratio is at most \(e^{\eta\pi}\) and cannot approximate a hard cutoff at retained coefficient \(1-\eta^2>0\). The estimate controls \(E(wK)\), not \(E(wK/s)\). Its right side costs the nonnegative deficit \(x-1/h\), which is not bounded by a constant multiple of \(V\) without further information. No unrestricted profile conclusion follows.

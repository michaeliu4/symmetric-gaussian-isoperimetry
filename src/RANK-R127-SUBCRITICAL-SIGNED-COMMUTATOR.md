# R127. The signed support resolves at the subcritical pressure scale

**Scope.** Adopt T114 regularity and notation, with \(H=u+b,\ U=Eu\ge0,\ h=d^{-1/2},\ b=o(h)\), \(d\to\infty\). Use normalized Gaussian boundary expectation E. Assume the unsigned saturation and clipping output
\[
 V=\operatorname{Var}s=o(h^2),\quad X=1-E q=O(h^2),\quad
 E q(z-h^2)=o(h^2),\quad E|q-1|M=o(h^{3/2}),
\]
\[
 \|B_1\|_F\le 2,\quad E\|A-B_1\|_F^2=o(h^2),\qquad
 E|\nabla^{\rm intr} B_1|^2=o(h^2),\qquad
 E|\nabla^{\rm amb} B_1|^2=O(h^2).
\]
Here \(B_1\) is the even T114 clipped tangential symmetric tensor commuting with A; \(s^2=q=|A|^2,\ z=\operatorname{tr}(A/s)^4,\ a=\operatorname{tr}(A/s)^3,\ M\ge\|A\|_{\rm op}\) the Ky Fan norm (ratios taken zero when \(s=0\)). These estimates require **no sign saturation**; in the use of T114 §§5–6 one has \(\|A^2-h^2 I\|\) small in place of \(\|A^2+\lambda A\|\) on bounded s. Assume also T114's radial shell and covariance inputs, in particular \(E[|X_{\rm pos}|^2; |X_{\rm pos}|^2>2d]=o(1)\) and bounded position covariance operator norm; write \(X_{\rm pos}\) for ambient position.

Then \(h U\to1\), not merely \(|hU|\le1+o(1)\). This is a relative step in the signed-intercept argument with Transport, not an independent asymptotic theorem about arbitrary surfaces.

## 1. A scale-one weighted commutator

Let \(B=B_1\). Stability, component by component on the centered even ambient tensor, gives \(E|B-EB|^2=O(h^2)\). Hence
\[
 E|B X_{\rm pos}|^2=O(1):
\]
the constant part costs a bounded amount by position covariance and \(\|EB\|_F\le 2\), and the centered part costs \(O(dh^2)\) within \(|X_{\rm pos}|^2\le2d\), with negligible tail by boundedness.

In a simultaneous diagonal frame write \(\kappa_i,\beta_i\) for the eigenvalues of A and B. The integrated commutator
\[
 E\sum_{ijk} B_{ik}(\nabla_i\nabla_j-\nabla_j\nabla_i)B_{jk}
       =\pm E\sum_{i<j}\kappa_i\kappa_j(\beta_i-\beta_j)^2
\]
by the Gauss equation, with overall sign depending on curvature convention, is \(o(1)\). Indeed integration by parts costs at most
\[
 E\big[|\operatorname{div} B|^2+|\nabla B|^2+
       |B X_{\rm pos}|\ |\operatorname{div}B|
       +|X_{\rm pos}|\,|B|\,|\nabla B|\big],
\]
where \(|\operatorname{div}B|^2\le d|\nabla^{\rm intr}B|^2\), and \(\nabla\) here is intrinsic. This is \(o(1)\) by the preceding bound and Cauchy. The distinction between \(B X_{\rm pos}\) and \(|B|\,|X_{\rm pos}|\) in the divergence term is important. The formula holds for Lipschitz B by approximation on compact regular pieces; cutoff errors vanish using bounded B, finite intrinsic derivative energy and T114 capacity. The curvature contraction is absolutely integrable because it is bounded in fixed d by a constant times q.

## 2. Identification of the trace

The last eigenvalue sum is
\[
                H\operatorname{tr}(A B^2)-(\operatorname{tr} A B)^2 .
\]
On \(s>2\) its absolute mean is \(o(1)\) by \(E[q;s>2]=o(h^2)\), \(|H|\le\sqrt d\,s\), and the bound on B. On \(s\le2\) replacing B by A costs \(o(1)\) by \(E|A-B|=o(h)\) and \(|H|\le 2/h\). There
\[
  E[\|A^2-h^2 I\|^2;s\le2]
   = E[q^2(z-h^2)+h^2(q-1)^2;s\le2]=o(h^2).
\]
Consequently \(E[H\operatorname{tr} A^3;s\le2]=E h^2 H^2+o(1)\), while \(E[q^2;s\le2]\to1\). Thus \(h^2E H^2\to1\). Since \(H=u+b\) and the dilation test gives \(2\operatorname{Var}u\le XU^2+bU\) with \(|U|\le\sqrt d\,Es+|b|\), we obtain \(hU\to1\) by the orientation assumption. In particular \(E[(hH-1)^2]\to0\). Pairing \(A^2-h^2 I\) against A on \(s\le2\) and using \(E[qM;s>2]=o(h^{3/2})\) gives
\[
                               E s^3 a=h+o(h).
\]
If \(b>0\), it follows from the support-centered test of s that
\[
 0\le E K_0+2 E(s-(Es)u/U)^2+Q_c(s)
                 \le b\big[(Es)^2/U-E s^3 a\big]=o(bh),
\]
where \(K_0=|\nabla A|^2-|\nabla s|^2\) and \(Q_c\) uses u/U correction. The same inequality at b=0 gives zero energy exactly. This is the scale at which the tiny signed pressure tilt becomes visible.

**Internal review.** Transport and the coordinator independently checked the weighted commutator, the separate radial-tail estimate for Bx, the trace comparison and the sign of the support-centered stability correction. Used only with the stated prior clipping and unsigned saturation controls.

# G32. Sharp dimension-uniform convex commutator coefficient for the T23 tensor

On a smooth compact convex Gaussian stationary hypersurface, with the conventions and divergence identity of Transport T23,
\[
 E[\operatorname{tr}A^4-(\operatorname{tr}A^3)^2/q]
 \le \gamma E K,\qquad
 \gamma=(1+\sqrt{59/27})/4,\quad 2\gamma^2-\gamma=4/27.
\]
Here \(q=|A|^2,\ s=\sqrt q,\ S=A/s,\ C=\nabla A,\ K=|C|^2-|\nabla s|^2\), the integrand on the left is zero at \(q=0\), and \(E\) denotes normalized Gaussian surface integral. This improves the general coefficient 1 of T23 under convexity. Sharpness refers only to pointwise algebra for this particular tensor, not to the integrated geometric inequality. The coefficient is weaker than the local asymptotic diffuse bound in T42.

The T23 integration by parts gives the left side as \(-E P\), where in a principal frame \(g_i=\sum_j S_j C_{ijj}\) and
\[
 P=\sum_{jkl}[S_k(S_j+S_l)-S_l^2]C_{jkl}^2-\sum_i g_i^2
  -2\sum_i g_i[S_i\sum_j S_j^2 C_{ijj}-S_i^2g_i].
\]
Prove \(P+\gamma K\ge0\). Pairwise distinct indices have symmetrized coefficient in \(P\) at least \(-1/3\) by nonnegativity of \(S_i\) and normalization \(\sum S_i^2=1\). For repeated indices, group by singleton \(i\) in \(ijj\), including \(iii\). As in T23 put \(t=S_i,\ z=t^2,\ p=1-z,\ v_j=C_{ijj},\ r_j=S_j\) for \(j\ne i,\ W=\sum_{j\ne i} r_jv_j,\ Z=\sum_{j\ne i}r_j^2v_j\). This block contributes
\[
 \gamma p v_i^2-2[t(p+\gamma)W+z Z]v_i
 +\sum_{j\ne i}(3\gamma-z+4tr_j)v_j^2-(2p-1+\gamma)W^2-2tWZ.
\]
The case \(p=0\) is immediate. Otherwise minimize over \(v_i\), drop nonnegative terms at \(r_j=0\), and divide by \(p\). Write \(\mathbb E\) for expectation with probabilities \(r_j^2/p\) on the remaining indices, with \(r=r_j,\ y=v_j/r_j\). It suffices that
\[
 \mathbb E D(r)y^2\ge a(\mathbb E y)^2+2b\mathbb E y\,\mathbb E(ry)+c(\mathbb E(ry))^2,
\]
where
\[
 D(r)=3\gamma-z+4tr,\quad a=p+\gamma+zp^2/\gamma,\quad
 b=t(1+zp/\gamma),\quad c=z^2/\gamma.
\]
Since \(ac-b^2=-zp(1+z/\gamma)\le0\), the right side is at most the square of \(\mathbb E[(\sqrt a+b r/\sqrt a)y]\). Cauchy therefore suffices if \(D(r)\ge a+2br+b^2 r^2/a\) for \(0\le r\le\sqrt p\). At zero this is \(2\gamma-1-zp^2/\gamma\ge0\) since \(zp^2\le4/27\). The linear surplus satisfies \(4t-2b=2t(1-zp/\gamma)\ge b^2\sqrt p/a\): indeed \(zp/\gamma\le1/(4\gamma)<5/12,\ t\sqrt p/a\le \sqrt{p(1-p)}/(p+\gamma)\le1/(2\sqrt{\gamma(1+\gamma)})\), and
\[
 2(1-5/12)>(1+5/12)^2/(2\sqrt{(3/5)(8/5)}).
\]
This completes the inequality.

For algebraic sharpness take \(z=1/3,\ p=2/3\), distribute the remaining \(r_j=\sqrt{p/(d-1)}\) equally in dimension \(d\), choose \(y=1\) and the optimal \(v_i\), and keep only this symmetric block of \(C\). For any smaller positive coefficient than \(\gamma\), \(D(0)-a<0\), so the block is eventually negative as \(d\to\infty\). The Codazzi symmetry is respected, but no global geometric realizability is presumed.

Scope: the compact case uses only the T23 divergence identity and symmetry; the extension to ends or singularities would use exactly the cutoff assumptions there. This is not a rigidity or isoperimetry proof.

## G33. Joint control of the commutator and trace gap

For any \(\gamma\ge1/\sqrt2\), set \(c_\gamma=2\gamma-1-4/(27\gamma)>0\). The stronger pointwise estimate, in hypersurface dimension d, is
\[
 P+\gamma K\ \ge\ \frac{|\nabla(H-s)|^2}{1/\gamma+(d-1)/c_\gamma}.
\]
In particular \(P+K\ge(23/(27d))|\nabla(H-s)|^2\). After integration this pays simultaneously for the T23 curvature commutator and for trace-gap dispersion via stability.

Indeed G32 with this larger parameter leaves, in each repeated block,
\[
 \gamma p(v_i-v_*)^2+c_\gamma\sum_{j\ne i}v_j^2,\qquad
 v_*=[t(p+\gamma)W+zZ]/(\gamma p).
\]
The nonzero residual follows directly from \(D(0)-a\ge c_\gamma\) and the same increasing-surplus estimate used in G32; the zero-\(r_j\) terms have coefficient \(3\gamma-z\ge c_\gamma\). For \(p>0\), expand
\[
 \partial_i(H-s)=(1-t)(v_i-v_*)+
 \sum_{j\ne i}\left[1-r_j+r_j(t\gamma+tp+z r_j)/(\gamma(1+t))\right]v_j .
\]
The bracket lies in [0,1], since \(tp+zr_j\le t\sqrt p(\sqrt p+t)\le1/\sqrt2\). Also \((1-t)^2/p\le1\). Weighted Cauchy proves the assertion. For \(p=0\) only the \(j\ne i\) terms of the derivative remain and the direct bound is immediate. The coefficient of \(1/d\) here is asymptotically sharp as a dimension-uniform block estimate by the same example as G32: the residual tends to \(p c_\gamma\) and \(|\partial_i(H-s)|^2/d\to p\).

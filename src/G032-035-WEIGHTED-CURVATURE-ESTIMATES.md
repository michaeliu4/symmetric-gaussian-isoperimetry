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

## G34. Localization at no extra cost for a range of curvature weights

Assume a compact smooth strictly convex stationary hypersurface with the same conventions, in particular \(s=\sqrt q>0\). For any positive \(C^1\) weight \(w(s)\), let \(\eta=s w'(s)/w(s)\). If \(-1\le\eta\le2(\sqrt2-1)\) pointwise, then
\[
 E\,w(s)\left[G+c(\eta)|\nabla(H-s)|^2/d\right]\le E\,w(s) K,\qquad
 G=\operatorname{tr}A^4-(\operatorname{tr}A^3)^2/q.
\]
One may take \(c\) piecewise linear through \((-1,1),(0,23/27),(1/2,7/16)\), and \(c(\eta)=1-\eta-\eta^2/4\) for \(\eta\ge1/2\). In particular \(w=1/s\) permits coefficient 1, larger than the unweighted coefficient \(23/27\).

**Weight derivative.** Use the T23 tensor \(B_{ijkl}=(A_{ik}(A^2)_{jl}-A_{jk}(A^2)_{il})/q\). In the principal frame, \(V_i=\sum B_{ijkl} C_{jkl}=s t(Z-tW)\) in the \(i\)-block notation of G32. Thus \(E\,w G=-E\,w P_\eta\), where \(P_\eta\) differs from \(P\) by adding \(\eta\, t g_i(Z-tW)\) in each singleton block. It suffices to establish the corresponding pointwise lower bound on \(P_\eta+K\). By affinity in \(\eta\) and G33 at zero, only \(\eta=-1\) and \(\eta\in[1/2,2(\sqrt2-1)]\) need checking.

**Shifted Schur argument.** Set \(\beta=\eta/2\). For \(p>0\) complete the square in the block exactly as in G32. The first term is \(p(v_i-v_*)^2\), where
\[
 v_*=[t(1+p+\beta z)W+z(1-\beta)Z]/p .
\]
The rest is
\[
 \sum_{j\ne i}D(r_j)v_j^2-\frac{aW^2+2bWZ+c_0 Z^2}{p},\qquad
 D(r)=3-z+4tr,\quad
 a=p+1+2\beta z+z(p+\beta z)^2,\quad
 b=(1-\beta)t[1+z(p+\beta z)],\quad c_0=(1-\beta)^2 z^2 .
\]
Here \(a>0\), \(ac_0-b^2=-(1-\beta)^2 zp(1+z)\le0\), so the same Cauchy step as in G32 bounds the residual from below by
\(\sum_{j\ne i}[D(r_j)-a-2br_j-b^2r_j^2/a]v_j^2\).
As in G33 the derivative re-expression has coefficients \(1-t\) for \(v_i-v_*\) and
\[
 1-r_j+\frac{r_j}{1+t}\{t+tp+zr_j+\beta z(t-r_j)\}
\]
for \(v_j\), the latter in [0,1]. Indeed \(tp+zr_j+\beta z(t-r_j)\le1\): for \(\beta=-1/2\) bound it by \(1/\sqrt2+(1/2)\max z\sqrt p=1/\sqrt2+1/(3\sqrt3)\), and for \(0\le\beta\le1\) interpolate the endpoint bounds \(1/\sqrt2\) and \(t\). Thus it suffices that
\[
 D(r)-a-2br-b^2r^2/a\ge c(\eta),\qquad 0\le r\le\sqrt p .
\]
The case \(p=0\) again follows directly because the weight term vanishes.

**Positive range.** For \(1/4\le\beta\le\sqrt2-1\), \(b/t\le (1-\beta)+1/4\le1\) by maximizing \(z(1-(1-\beta)z)\), with the continuous meaning at zero. Since \(a\ge1\), the terms involving \(r\) have nonnegative sum. The difference at zero is \(1-2\beta z-z(1-(1-\beta)z)^2\), decreasing in \(z\) since its derivative is at most \(-2\beta+1/3<0\). Its minimum at 1 gives \(1-\eta-\eta^2/4\).

**Negative endpoint.** For \(\beta=-1/2\) put \(L=2-3z,\ A=4a=8p+zL^2,\ J=2-3zL>0,\ C_0=2+zL\). The desired left side minus 1 is concave in \(r\), and at zero is \(z^2(12-9z)/4\ge0\). At \(r=\sqrt p\), use \(\sqrt{zp}\ge zp(3-4zp)\), which is the tangent bound for \((zp)^{-1/2}\) at \(1/4\). The result is bounded below by \(z\,T(z)/(4A)\), where
\[
 T(z)=A z(12-9z)+2A p J(3-4zp)-9p C_0^2.
\]
Here is a short rational positivity certificate. In ascending powers, \(T\) has coefficients \((60,-500,1496,-1780,-101,3042,-4158,2592,-648)\). The coefficients of \([3(1+x)]^8 T(z)\) for the two substitutions
\(z=x/[3(1+x)]\) and \(z=(1+3x)/[3(1+x)]\) are respectively
\[
 (393660,2055780,4458564,5192424,3471579,1308150,252234,22194,1863),
 \quad(1863,324,546264,2123172,3390174,2854764,1143072,288684,19683).
\]
Both are strictly positive for \(x\ge0\) and together cover \(0\le z\le1\) by continuity. This finishes the proof.

**Fallback for arbitrary logarithmic slopes.** If \(\eta\) is unrestricted and \(R=P+\gamma K,\ c_\gamma=2\gamma-1-4/(27\gamma)\) as in G33, then
\[
 E\,w(G+R)\le E\,w\left[\gamma K+|\eta|\sqrt{3KR/(2c_\gamma)}\right].
\]
Indeed \(G/q^2=\sum_{i<j}S_i^2 S_j^2(S_i-S_j)^2\) gives \(|V|^2\le G R/(q c_\gamma)\) by blockwise Cauchy and the G33 residual. In each block \(G/q^2\le\sum_j S_j^2(S_j-t)^2\le p\) since the weighted variance is minimized at the mean. Also \(K_i\ge2p\,g_i^2/(3-2p)\) by Cauchy with weights 1 and 3 on the block. Consequently \(G|\nabla s|^2/q^2\le3K/2\); insert this in the weight derivative. These formulas do not assert an unrestricted compact-support cutoff without cost. A weight depending on variables other than \(s\) creates further terms.

## G35. Exact ratio budget and a quadratic-growth trace dispersion inequality

Assume again a smooth compact strictly convex centrally symmetric Gaussian stationary hypersurface, \(H=u-b\), \(u=x\cdot\nu\), \(b\ge0\). The following uses stationarity alone except where indicated. Put \(S_*=A/H\), \(g=s/H\), and write \(\Pi\) for the tangent projection. The intrinsic Simons identity and its trace give
\[
 D_{\mu H^2} S_*=-\frac bH\left(A^2-q S_*\right)
\]
for Gaussian surface measure \(\mu\). Pair with \(S_*\) and integrate:
\[
 E K+ E H^2|\nabla g|^2
 =E H^2|\nabla S_*|^2
 = b E F,\qquad F=\operatorname{tr}A^3-q^2/H.
\]
The first equality uses the orthogonal radial and angular decomposition \(A=s(A/s)\). The quantity \(HF=\sum_{i<j}\kappa_i\kappa_j(\kappa_i-\kappa_j)^2\) is nonnegative.

Combining G33 at \(\gamma=1\) gives the explicit square completion
\[
 E\left[\frac{23}{27d}|\nabla(H-s)|^2
       +H^2|\nabla g|^2+
       \left|A^2-\left(\frac{\operatorname{tr}A^3}q+\frac b2\right)A
                  +\frac{bq}{2H}\Pi\right|^2\right]
 \ \le\ \frac{b^2}{4}E\left[q\left(\frac{d q}{H^2}-1\right)\right].
\]
Indeed the commutator is \(|V|^2,\ V=A^2-(\operatorname{tr}A^3/q)A\); for \(W=\Pi-(H/q)A\), \(\langle V,W\rangle=-HF/q,\ |W|^2=d-H^2/q\). The formula follows by moving \(-bF\) into \(|V+(bq/(2H))W|^2\). The right side is at most \(b^2(d-1)E q/4\), of only quadratic curvature growth, and vanishes at spheres. Replacing \(\gamma=1\) by any G33 parameter changes the commutator square to \(\gamma^{-1}|V+(\gamma bq/(2H))W|^2\), the right side to \(\gamma b^2 E[q(dq/H^2-1)]/4\), and the first gradient coefficient to \([1+\gamma(d-1)/c_\gamma]^{-1}\).

Under ordinary even stability one may further replace the second term on the left after integration by
\(E[(2-bq/H)(s-(E s/E H)H)^2]\),
by testing the centered field \(H(g-E s/E H)\) and using \(L H=2H-bq\). This replacement can be negative at high curvature, unlike the preceding gradient version. The first term controls \(E(1+q)(H-s-E(H-s))^2\), or the integrated expression of T48. No global rigidity is deduced just from this dispersion estimate.

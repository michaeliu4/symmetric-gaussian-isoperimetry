# R130. Direct mean-curvature and support-sensitive caps from the exterior norm

In the same compact convex setting as R123 write \(d=n-1,\ Q=E q,\ q=\sum\kappa_i^2,\ U=E u,\ H=u-b,\ C=3-Q,\ A=P/(1-\gamma(K))\). E denotes normalized Gaussian surface expectation. Let \(a\le A\), and let r be any positive radius such that \(\hat b=r-d/r\ge b\). In particular one may take the R123 rounded-up radius at the upper pressure endpoint. Write \(q_0=d/r^2,\ \delta=q_0-Q,\ \sigma=r-U\ge0\) by dilation. Define
\[
 I=\int(1+t/r)^d,\qquad g=1/a-I,
\]
where here and below all integrals are on \(t\ge0\) against \(e^{-rt-t^2/2}dt\). Define
\[
 J=\tfrac12\int t^2(1+t/r)^{d-1},\quad
 L=\tfrac1{6r}\int t^3(1+t/r)^{d-2},\quad
 V=\tfrac18\int t^4(1+t/r)^{d-2},\quad X=V+\tfrac r{8d}\int t^3(1+t/r)^{d-2}.
\]

**Claim.** For \(d\ge2\),
\[
         J\delta+X(\delta_+)^2\le g,\qquad
         (J-L)\delta+2L\sigma/r+V(\delta_+)^2\le g.              \tag{130.1}
\]
These effective inequalities are independent of any assumed rank-shape alignment or stability beyond the setup. In particular \(J\) can replace the earlier R123 divisor in the linear tangent bound when \(\delta\ge0\). Neither inequality alone gives a direct comparison of the whole profile.

**Proof.** Let \(\psi(y)=(1+y)e^{-y}\) for \(y\ge0\). The exact exterior tube integrates \(e^{-bt-t^2/2}E\prod_i\psi(t\kappa_i)\) to \(1/A\). At each \(t\ge0\), \(s\mapsto\log\psi(t\sqrt s)\) is convex by the derivative \(-t^2/(2(1+t\sqrt s))\). Jensen over all principal curvatures and the surface therefore gives
\[
 1/a\ge\int_0^\infty e^{-\hat b t-t^2/2}\psi(t\sqrt{Q/d})^d\,dt .
\]
At \(Q=q_0\) this integral is I; its derivative in Q is \(-J\), its second derivative \(2X\). Indeed, pointwise the first and second logarithmic derivatives are
\[
 -\frac{t^2}{2(1+t\sqrt{Q/d})},\qquad
 \frac{t^3}{4\sqrt{dQ}(1+t\sqrt{Q/d})^2}.
\]
Thus the integrand's second derivative decreases with Q, and a lower Taylor bound gives the first inequality for \(\delta\ge0\); use the first-order tangent for \(\delta<0\). All differentiations here are at positive Q or may be taken pointwise before integration.

For the second inequality, on \(y\ge0,\ x=t/r\), use
\[
 \log\psi(y)-\log\psi(x)\ \ge\
 \frac{x^2-y^2}{2(1+x)}+\frac{x(y-x)^2}{6(1+x)^2}.
\]
Indeed subtract the quadratic tangent term and integrate \(z(z-x)/((1+x)(1+z))\) from x to y. After division by \((y-x)^2\) the result is increasing in y by linear rescaling \(z=x+(y-x)v\). Its value at zero is at least \(x/[6(1+x)^2]\) by \(1+z\le1+x\). With \(y=t\kappa_i\), the sum of squared differences after expectation is
\[
 E\sum_i(t\kappa_i-x)^2=t^2[-\delta+2\sigma/r-2(\hat b-b)/r].
\]
The loss from \(\hat b-b\) is paid by its linear term \((\hat b-b)t\) in the exterior exponent because \(xt^2/[3r(1+x)^2]\le t\). Thus Jensen for the outer exponential bounds the integrand divided by its value at the reference node below by
\[
 \exp\left( \frac{t^2\delta}{2(1+x)}
                   +\frac{x t^2}{6(1+x)^2}(-\delta+2\sigma/r)\right).
\]
The second summand is nonnegative by the last squared-difference identity. Keeping both linear terms and the square of the positive part of the first one proves the second claim on integration. Notice that L can safely be replaced by any smaller nonnegative number.

**Exact replay.** The companion rank-R130.js and rank-R130.out use R123's conservative Mills integer arithmetic, \(a=1.2804034\), and all b upper endpoints in the .0025 grid above the R121 floors and through .38. This grid occasionally extends beyond a rank's feasible pressure and makes no assertion of existence. Each output row is
\[
 n,\quad10^4 b_+,\quad10^7 r,\quad10^4 A_0,\quad10^3 e,\quad10^4 A_1,\quad10^4 w .
\]
It certifies simultaneously \(C<A_0\) and \(C<A_1-w(r-U)\). For the first, test \(J\alpha+X\alpha^2>g\) at \(\alpha=A_0-3+q_0>0\). For the second, use \((\delta_+)^2\ge2e\delta-e^2\), replacing L,V by their computed lower bounds before this operation. Then test
\[
  (A_1-3+q_0)(J-L+2Ve)>g+Ve^2,\qquad
  w(J-L+2Ve)\le2L/r
\]
with the lower and upper J bounds respectively. Both follow by integer sign tests. The reported eighth-branch numerical hypotheses remain those of R121, conditional on the branch setup; the two analytical inequalities are unrestricted by that application.

**Internal review.** The coordinator checked the exterior Jensen, two Taylor inequalities, support-defect coefficient and arithmetic directions. All 1,126 output rows matched an independent rerun of the exact integer code. These are improved inputs for the conditional eighth-branch test, not any new complete rank exclusions.

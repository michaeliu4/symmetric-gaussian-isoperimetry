# B123. Optimize the clipping meter before taking an angular moment

This is an algebraic improvement to the scalar upper bound in V94, not a new angular comparison or pressure strip. Assume the B121 bound \(b^2\|R_h\|_F^2\le A_0=.169\), \(.15\le b\le.20\), and the same field h. For \(s\le4\), \(h>.33\) (the lower of the two fields is at least \(.89\cdot4^{-.70}\)). Specify each clipping threshold **after** the global stability and integration-by-parts step, so these threshold choices are never differentiated. A common gradient metric using the cap 4 still dominates.

For a principal curvature \(\kappa>0\), the sum of the scalar Young and clipping terms is bounded by
\[
 b h^2\kappa^3/(1-bL_i)+A_0\kappa(\kappa-L_i),\qquad
 0\le L_i\le\min(\kappa,4).
\]
Indeed \(A_0\) majorizes \(b^2|R_h e_i|^2\) for each principal direction. Optimize at \(L_i=\operatorname{clip}((1-bh\kappa/\sqrt{A_0})/b,\,0,\,\min(\kappa,4))\).
Put \(t_0=[b(1+h/\sqrt{A_0})]^{-1}\), \(t_1=\sqrt{A_0}/(bh)\); in this radius regime \(t_0<4\). The optimized expression divided by \(b h^2\kappa^2\) is exactly
\[
 R(\kappa)=
 \begin{cases}
 \kappa/(1-b\kappa),&0\le\kappa\le t_0,\\
 (A_0+2h\sqrt{A_0})/(b h^2)-A_0/(b^2h^2\kappa),&t_0\le\kappa\le t_1,\\
 \kappa+A_0/(b h^2),&\kappa\ge t_1.
 \end{cases}
\]
It is continuously differentiable, convex before \(t_0\), concave from \(t_0\) to \(t_1\), then affine. Cap 4 is never active for this optimizer, since all chosen \(L_i\le t_0\).

At \(\mu=sx=\sum_i\alpha_i^2\kappa_i\), let \(d_0=1-bt_0\). Define \(C_\mu\) as any upper coefficient of the positive quadratic tangent error, so that
\[
 \sum_i\alpha_i^2 R(\kappa_i)\le R(\mu)+C_\mu s^2 V .
\]
The following analytic choices are valid:

* If \(\mu\ge 2/[b(1+2h/\sqrt{A_0})]\), take \(C_\mu=0\). The tangent lies above \(R\) on \([t_0,\infty)\) by concavity, and its intercept is nonnegative, so convexity below \(t_0\) finishes the comparison.
* If \(0\le \mu\le t_0\), write \(d_\mu=1-b\mu\). One may take
\[
 C_\mu=\frac{b(d_\mu+d_0)^2}{4d_\mu^3d_0^2}.
\]
Below \(t_0\) this dominates the exact rational tangent remainder coefficient \(b/[d_\mu^2(1-b\kappa)]\) by arithmetic–geometric mean. Above \(t_0\), continue with its tangent there, which dominates the concave part. The tangent error then grows affinely with slope \(b(t_0-\mu)(d_\mu+d_0)/(d_\mu^2 d_0^2)\); optimize that affine error divided by \((\kappa-\mu)^2\) to get the formula. At \(\mu=t_0\) take the continuous limit.
* Otherwise \(\mu>t_0\), the tangent intercept \(c<0\) and the tangent error at \(t_0\) is \(R_1=-A_0(\mu-t_0)^2/(b^2h^2\mu^2t_0)\). A convex chord bounds the positive tangent error by \((-c)(1-\kappa/u)_+\), where \(u=t_0(-c)/(-c-R_1)\). Thus the sharp upper coefficient for this chord is \((-c)/\mu^2\) if \(\mu\ge2u\), and \((-c)/[4u(\mu-u)]\) otherwise. The globally valid \(b/d_0^3\) (upper curvature of \(R\) divided by 2) can be used whenever it is smaller.

Since \(q=s^2\), the scalar regression is thus charged by \(bh^2 q R(\mu)+bh^2 C_\mu G\) in this radius regime. There is **no second clipping charge**: it is already included in \(R\) by optimization. This bound may be combined with an independent fixed-threshold outer estimate such as R210, choosing the metric only at the pointwise Young step.
# G208. The common virtual chamber for the support, cubic and radial drifts

**Claim.** The support-preserving spike which controls V182 in fact controls **every** singleton quadratic with positive affine diagonal off the distinguished slot and arbitrary couplings through \(\sum v_j,\sum r_jv_j,\sum r_j^2v_j\). In particular the Gauss estimate may be made with a weight depending simultaneously on curvature length, normalized cubic curvature, and normalized mean curvature. The proof uses interval-majorization of an ellipsoid, not a search over slot multiplicities. This is an analytic reduction; no additional knot range follows automatically.

## 1. One chamber for an entire class of quadratic forms

Fix nonnegative off-slot numbers \(r_j\) with \(n\) slots, including zeros, and power sums \(S,p,u\) of orders 1,2,3. Assume \(p>0\). Let the V182 upper spike R be the largest admissible isolated slot obtained from
\[
     R^3+(p-R^2)^2/(S-R)=u,\quad p/S\le R\le\sqrt p,\quad
     h=(p-R^2)/(S-R).
\]
Take the equal case \(Su=p^2\) directly on its actual atoms 0 and \(p/S\). Otherwise \(0<h<R\) and \(R<\sqrt p\), and \(R\ge\max r_j\) by the V182 Cauchy argument. Take *counting* weights
\[
 n_R=1,\qquad n_h=(S-R)^2/(p-R^2),\qquad n_0=n-1-n_h .
\]
They match the four prescribed sums \(n,S,p,u\). Although \(n_h\) need not be an integer, **all weights are nonnegative**, since
\[
      n_0Rh^2=\sum_j(R-r_j)(r_j-h)^2\ge0.
\]
In particular the virtual chamber really does preserve the first three off-slot power sums and the ambient dimension at once.

Let \(D(r)=L+Br>0\) on \([0,R]\), let \(v\in\mathbb R^n\), and let \(b(r)=(1,r,r^2)^{\mathsf T}\). For any fixed auxiliary column \(\xi\) and arbitrary quadratic form \(\mathcal A\), compare
\[
       \sum_j D(r_j)v_j^2+\mathcal A\!\left(\xi,\sum_j b(r_j)v_j\right).    \tag{208.1}
\]
On the virtual chamber the substitutions are
\[
 \sum_{\alpha\in\{0,h,R\}}D(\alpha)V_\alpha^2,\qquad
 \sum_{\alpha\in\{0,h,R\}}\sqrt{n_\alpha}\,b(\alpha)V_\alpha.
\]
The virtual test being nonnegative for all \(V,\xi\) implies (208.1) is nonnegative for all \(v,\xi\). In fact the infimum over the original v for fixed \(\xi\) is at least that over V.

To see this, for every column q the squared support function of the aggregate image of the diagonal unit ball is the sum of
\[
 \psi(r)=\frac{(q_0+q_1 r+q_2 r^2)^2}{L+Br},\qquad
 \psi''''(r)=\frac{24(q_0 B^2-q_1BL+q_2L^2)^2}{(L+Br)^5}\ge0 .
\]
The cubic Hermite interpolant at 0,R with double contact at h majorizes \(\psi\) on the entire interval. This follows from the sign of \(r(r-R)(r-h)^2\); equivalently the difference is this product times a nonpositive constant divided by \(L+Br\). Its sum is fixed by the four moments. Therefore the original squared support function is bounded by the virtual one in every direction. The image is a compact convex ellipsoid, possibly singular; support ordering gives containment. Every aggregate from v can thus be represented by a virtual V of no greater diagonal cost. This proves the claim even for an indefinite \(\mathcal A\). The Hermite nodes are the same for every q and every positive affine D. In the moment relaxation allowing real multiplicities the bound is sharp, by choosing the virtual law itself.

## 2. Application to a support-dependent Gaussian weight

Use the notation and assumptions of G207a. Fix \(a>0\), and call the normalized mean curvature \(Z_s=a\,\operatorname{tr}(A/s)\), a multiple of the support after the usual constant pressure shift. Choose one smooth positive weight \(w=w(s,x,Z_s)\) on the surface. Then
\[
 s\partial_i Z_s=a\left(v_i+\sum_{j\ne i}v_j\right)-Z_s g.
\]
The additional singleton term over G207a is exactly
\[
  \frac{w_{Z_s}}w\, t\,\delta
  \left[a\left(v_i+\sum_{j\ne i}v_j\right)-Z_s g\right].
\]
It couples only the allowed three aggregates and \(v_i\). With any \(c\ge1/3,\ t<1\), the off-axis diagonal coefficient in \(\mathcal P_i+cK_i\) remains \(3c-t^2+4tr\), positive on the full interval. Hence the simultaneous estimate for all spectra with these moments reduces to the indicated **four-dimensional real symmetric pencil** with positions \(v_i,V_0,V_h,V_R\). Its K coefficient is positive definite:
\[
 v_i^2+3|V|^2-\left(tv_i+\sum\sqrt{n_\alpha}\,\alpha V_\alpha\right)^2
 \ \ge 2|V|^2
\]
by \(t^2+p=1\), with equality at zero cost only for the zero column since \(p>0\). Unused ghost coordinates with zero weight do no harm. As in G207a the price above the floor is the largest root of a real-rooted polynomial, with one-sided Newton approximants from any upper start. If \(p=0\), all \(r_j=0\), the derivative adjustment contains \(\delta=0\) and the original test suffices. All-distinct slots never enter the differentiated weight.

The result controls only this class of diagonal-plus-aggregate forms. In particular it does not assert that a general hinge gradient, a penalty with arbitrary r-dependent off-axis diagonal, or an unweighted scalar price is maximized at a spike. Nor can one optimize the derivatives of w independently at individual spectra without producing a common weight.

**Scope clarification.** Sharpness on real-multiplicity laws is within the moment relaxation *restricted to support* ([0,R]). The bound R follows for the original counting spectrum by isolating a full slot. A fractional atom of mass below one beyond R is not covered by that isolation and is not admitted to this relaxation.

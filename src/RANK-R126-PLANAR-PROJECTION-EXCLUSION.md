# R126. A two-coordinate stationary projection exclusion at arbitrary mass, without convexity

**Statement.** Let Gaussian chambers in possibly varying dimensions be centrally symmetric, have masses bounded away from 0 and 1, and have \(\limsup P\le1/\sqrt\pi\). Suppose their boundaries satisfy \(H-u=b\to0\), \(E|A|^2=O(1)\), \(E|A|^2|\nu_\perp|^2\to0\), with \(\perp\) denoting projection away from chosen two-planes. Use compact smooth boundaries, or the regularity and capacity input of T114 with closed singular locus of Hausdorff dimension strictly less than ambient dimension minus two. In the latter case the chamber is represented by its regular boundary up to the indicated singular locus, with no other accumulation points. Then
\[
                         E|\nu_\perp|^2\not\to0.
\]
In particular \(E|A|^3\le C\) suffices for the curvature hypotheses in a putative collapsing sequence. The conclusion applies also to projection onto a line by enlarging the chosen space to a two-plane. There is no half-volume, curvature-sign, convexity, or isoperimetric-optimality assumption.

Here \(E\) is normalized boundary Gaussian expectation, \(P\) is probability-normalized Gaussian perimeter, \(A=\nabla_\Sigma\nu\), \(u=X\cdot\nu\). The only use of central symmetry will be to discard a limiting straight line. A projected *averaged* unoriented varifold need not automatically have integral multiplicity; the slice transfer below is essential.

## 1. Most individual slices realize the limiting oriented measure

Assume a contrary sequence. Rotate coordinates \(X=(z,y)\), \(z\in\mathbb R^2\); write \(w=\nu_z\), \(a=\nu_y\), \(t=|a|\), and \(d\mu=P\,d\Pr_\Sigma\) for the unnormalized Gaussian boundary measure. We have \(E|A P_y|^2=E[q t^2]=o(1)\), \(q=|A|^2\), using \(D\nu=-q\nu\) and integration by parts on the components of a, where \(D=\Delta_\Sigma-X^\top\cdot\nabla_\Sigma\) and the ambient extension of A is zero on the normal. In the noncompact case the first-order cutoffs and \(Eq<\infty\) justify the same identity. Pass to a subsequence along which the pushforwards of \(\mu\) by \((z,w)\) converge vaguely to a finite measure \(\lambda\) on \(\mathbb R^2\times S^1\), with total mass at most \(1/\sqrt\pi\); the unit length follows from \(Et^2\to0\). Likewise the indicators converge in Gaussian \(L^1\) to \({\bf1}_C(z)\) for some nontrivial symmetric planar set C: the conditional means in z have uniformly bounded Gaussian BV norm and the omitted-coordinate Gaussian Cheeger inequality bounds the distance to those means by \(O(\int t\,d\mu)=o(1)\). Local BV compactness and Gaussian tails suffice. In particular the normal measure of C is the w moment of \(\lambda\), by Gaussian divergence on fields in z.

For any compactly z-supported smooth \(\phi(z,w)\), use a smooth cutoff \(\chi(t)\) equal to one for \(t\le1/4\), zero for \(t\ge1/2\). Define
\[
    g(y)=\int_{\Sigma_y}\chi(t)\phi(z,w)\,\frac{\varphi_2(z)}{|w|}
                                               \,d\mathcal H^1(z),
\]
where \(\Sigma_y\) is the regular slice and \(\varphi_2\) the planar Gaussian density. Coarea to y has Jacobian \(|w|\), so \(\int g\,d\gamma_y\to\int\phi\,d\lambda\). In fact
\[
                          |D_{\gamma_y}g|(\mathbb R^{n-2})=o(1).       \tag{126.1}
\]
For each omitted coordinate unit vector e take the tangent lift
\(Y_e=e-\nu_e w/|w|^2\) on the cutoff support, with w viewed as a planar vector. For test functions of y, \(Y_e f(y)=\partial_e f(y)\) exactly. Its surface Gaussian divergence equals \(-y_e\) plus an error whose Euclidean norm over e is \(O(t(|A|+|z|))\): differentiating \(\nu_e\) contracts its tangent gradient with \(w^\top\), of length \(|w|t\); divergence of \(w/|w|^2\) costs \(O(|A|)\) because the projection has rank two. Differentiating \(\phi\) via the lifts costs at most \(C_\phi(t+|AP_y|+t|A|)\) in the same norm. The cutoff derivative costs \(C |A|{\bf1}_{t\ge1/4}\). Each contribution integrates to \(o(1)\) by the energy bounds. Integrate tangential divergence against the components of any compactly supported test vector field on the y space of sup norm at most one; coarea gives (126.1). All tests are compactly supported in the two variable groups, and any singular-locus cutoff errors vanish by the assumed capacity bounds in each fixed dimension.

Gaussian Cheeger now yields \(g\to\int\phi\,d\lambda\) in \(L^1(d\gamma_y)\). This remains true for *ordinary unweighted-by-Jacobian* Gaussian curve integrals on the part \(t<\theta\), for any \(\theta\in[1/4,1/2]\), with w replaced by \(w/|w|\). Indeed the mean absolute errors from all replacements are \(O_\phi(\int t^2\,d\mu)=o(1)\) by coarea.

## 2. Compactness of planar arcs and multiplicity

Choose a regular threshold \(\theta\in[1/4,1/2]\) per index so the expected total Gaussian weight of endpoints of the retained slice arcs \(t<\theta\) tends to zero. This follows by coarea in the slices and averaging over thresholds: the derivative of t along the unit slice tangent is at most \(|A|\), and \(\int_{t\ge1/4}|A|\,d\mu=o(1)\). Choose generic thresholds and slices by Sard and Fubini. The curvature of a retained slice has absolute value at most \(|A|/|w|\le2|A|\), by differentiating the tangent along the planar curve. Its expected weighted squared integral is bounded by coarea. Generic slices avoid any singular locus since its projection to y has Lebesgue measure zero.

Consequently there exist individual slices for which the retained curves converge as oriented normal measures to \(\lambda\) on all compactly supported tests, have uniformly bounded Gaussian length and Gaussian squared-curvature integral, and have no endpoints in any fixed compact set for all sufficiently late indices. Indeed use Markov on the two uniformly bounded quantities, the vanishing expected endpoint weight, and the \(L^1\) convergence for a countable dense family, taking a diagonal subsequence.

After stripping off the Gaussian factor, the limit is locally an integer collection of \(C^1\), \(W^{2,2}\) curves without endpoints. Here are direct details. In any ball \(B_L\) restrict to connected arcs inside a slightly larger ball of radius between \(L+1\) and \(L+2\) transverse to all the selected curves. Each arc meeting \(B_L\) either reaches this larger circle and has length at least one or is a closed curve whose total absolute curvature is at least two (the unit tangent has mean zero). Thus their number is bounded by the local bounds on length and squared curvature. The same bounds prevent a closed component shrinking to a point. Extract each by arclength parametrization rescaled to the unit interval: speeds are bounded above and away from zero, and the tangent derivatives are bounded in \(L^2\). Subsequences converge in \(C^1\), giving the assertion on the interior of \(B_L\), including multiplicities and the continuous normal choices along the arcs.

By first variation on fields depending only on z,
\[
 \int[(I-ww^\top):DX-z\cdot X]\,d\lambda=0 .
\]
For noncompact surfaces one may first cut off in y and then pass to the limit; \(b\to0\). Denote the associated unweighted length by \(d\ell=\varphi_2^{-1}d\lambda\), and use \(p^\perp=(p\cdot w)w\) for planar normal projection. Fix a planar point p. For \(0\le t<1,\ \sigma=1-t^2\), the function
\[
       F(t)=\frac1{\sqrt{2\pi\sigma}}\int
                         e^{-|z-tp|^2/(2\sigma)}\,d\ell
\]
is nonincreasing, with \(F(0)=\sqrt{2\pi}\,\lambda(\mathrm{all})\le\sqrt2\). For \(t>0\) differentiate and test first variation with \(X=(tz-p)e^{|z|^2/2-|z-tp|^2/(2\sigma)}\). This gives
\[
    F'(t)=-\frac{t}{\sigma^2\sqrt{2\pi\sigma}}
           \int |(tz-p)^\perp|^2 e^{-|z-tp|^2/(2\sigma)}\,d\ell .
\]
Gaussian decay relative to \(\lambda\) permits the tests and differentiation for \(t>0\); the relative exponential is bounded by \(e^{|p|^2/2}\) by completing the square, yielding continuity at zero. As \(t\uparrow1\) each regular arc through p contributes at least one in the limit inferior (rescale arclength at p; the center shift is \(o(\sqrt\sigma)\)). Thus two sheets through any point are impossible. The limiting support is therefore a properly embedded multiplicity-one \(C^1\) curve system, with the normal measure of C having a unit orientation there. In particular it is nonempty.

## 3. The planar contradiction

Local first variation now gives smooth self-shrinking curves \(\kappa=z\cdot w\) by the graph equation and bootstrapping (or integrate the weak tangent equation along arclength). Along each component \(\kappa e^{-|z|^2/2}\) is constant. A zero constant gives a line through the origin. A nonzero constant forces bounded radius by \(|\kappa|\le|z|\), hence a closed embedded component. It has one curvature sign, so is strictly convex, encloses the origin by the support equation, and centrally symmetric as the whole system is symmetric and two disjoint such components are impossible. As in V42 §3, its positive support g obeys \(g''+g=1/g\), is \(\pi\)-periodic, and \(v=(g^2)'\) has mean zero and satisfies \(v''+(4-2/g^2)v=0\). Wirtinger forces \(v=0,\ g=1\). But the unit circle has Gaussian perimeter \(e^{-1/2}>1/\sqrt\pi\). A line cannot coexist with a closed component or another line because each would intersect it. A lone line would force the limiting indicator to be constant on the two open half-planes and central symmetry would make these constants equal. This contradicts nontriviality, completing the proof.

**Internal scope check.** The coordinator independently checked the coarea tangent lift and divergence, generic-slice selection with dimension-uniform integrated bounds, and the Gaussian monotonicity normalization and multiplicity step. The two-plane projection exclusion is a scoped sequential result, not classification of all minimizers.

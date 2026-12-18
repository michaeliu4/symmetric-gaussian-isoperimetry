# R170. An endpoint obstruction for uniform angular multipliers

Fix tangent dimension \(d\ge2\) and positive-definite A. Consider a \(C^1\) matrix field \(G(A)\) paired directly with the Simons equation. After integration by parts its pointwise quadratic gradient contribution on a Codazzi tensor \(T\in\operatorname{Sym}^3(\mathbb R^d)\) is
\[
 B_G(A;T)=\sum_i \langle DG(A)[T_i],T_i\rangle,\qquad (T_i)_{jk}=T_{ijk}.
\]
The field need not be an exact gradient. Suppose \(G\) has a **negative degree** leading term \(G_0\), i.e. for some \(h>0\), at each positive-definite A,
\[
 t^h G(tA)\to G_0(A),\qquad t^{h+1}DG(tA)\to DG_0(A)
                 \quad(t\downarrow0),
\]
with \(G_0\) continuously differentiable and bounded on positive-definite A of Frobenius norm one. No regularity of derivatives at a singular matrix is required. Suppose only that the leading quadratic form is nonnegative on pure tensors \(T=e_i^{\otimes3}\) in a principal frame, at every positive diagonal A. For example this is necessary if the entire pointwise estimate after scaling has only nonpositive additional terms, such as subtracted squares of test derivatives.

Then every principal diagonal component of \(G_0\) is nonpositive, and in particular
\[
                      \langle G_0(A),A\rangle\le0.
\]
Indeed the pure contraction is exactly \(\partial_{\kappa_i}(G_0)_{ii}\). Hold all other positive eigenvalues fixed and increase \(\kappa_i\) on that ray. The component is nondecreasing, but must tend to zero as \(\kappa_i\to\infty\), since \(G_0\) is homogeneous of degree \(-h\) by the scaling limit and the angular field is bounded. This proves the assertion on every diagonal ray; to use the stated conclusion in all frames assume equivariance, or impose the hypothesis in each principal frame.

**Consequence for R167/G139.** Their radial part has order \(s^{-1-r}\), \(r=7/8,\ s=|A|\), with a strictly positive coefficient on the radial pairing. The homogeneous tangential angular moments have zero such pairing. It is impossible to extend the leading low-s pointwise Codazzi design to all angular directions merely by adding bounded homogeneous angular fields of this same degree, even with arbitrarily many new moments, while keeping positive radial pairing at any interior direction. This obstruction does not rule out estimates on actual restricted curvature jets, integrated or localized tests, lower powers involving independent positive derivative terms, an angular factor singular as \(p\to1\), or a modified low-s law. In particular it is not an obstruction to the conjecture.

## Candidate endpoint bypass, not a global certificate

A sign-compatible way to avoid the homogeneity hypothesis at a **pure rank-one jet** is to remove the singularity and change the sign of the offset in the scalar stability test. In normalized variables \(s=|A|\), \(p=\kappa_{\max}/s\), write
\[
 G_i=P(s)a_i+(R(s)-P(s))h_i(\alpha),\qquad f=s-\sigma_x+H(\alpha),
 \qquad \alpha=A/s,\ a_i=\kappa_i/s.
\]
At a rank-one jet \(a_1=1\), use \(h_1=1\), other components zero, choose \(H\) so \(f=s+1.5\), and choose \(R=s\). In the pure scaling direction \(R'=|f_s|^2=1\), while the singleton correction in direction \((i,1,1)\), \(i\ne1\), is \(R'+2R/s-|f_s|^2=2\). For the scalar sign,
\[
 4(1-Y)-\delta sR+(.98+s^2)(s+1.5)^2>0
\]
for \(0<b\le.065\) and the T131 diffuse secant bounds \(C\le.567,\ 0<\gamma\le1.004b\). Indeed \(Y\le Y(0)\le C\sqrt{2\pi}e^{b^2/2}<1.425\) by monotonicity of \(\psi\) along each ray and the nonpositive contribution of the odd tilt, and the residual cubic has positive coefficients and constant at least \(2.205-1.70>0\). The sign at the single jet does **not** solve the transition to diffuse angular data. In particular simply adjoining this endpoint at all s to the old singular law with any bounded degree-\((-1-r)\) angular cutoff would encounter the obstruction above. A regularized law, derivative estimates through the whole transition, and a new centering argument are still needed.

## R173. Inverse-angular gauge and its exact square price

Let the hypersurface be smooth, compact, convex, stationary for Gaussian perimeter, with outward normal \(\nu\), \(A=d\nu\) its tangential shape operator in tangent dimension d, \(u=X\cdot\nu,\ H=\operatorname{tr}A=u-b\) with constant \(b\ge0\). Use normalized Gaussian area E, \(\mathscr D=\Delta-\nabla_{X^T}\) including its metric rough version, \(q=s^2=|A|^2,\ \alpha=A/s,\ a_i=\kappa_i/s\) in a principal frame, \(x=\sum a_i^3,\ K=|\nabla A|^2-|\nabla s|^2,\ \delta=q-1+bsx\). Thus \(x\) is angular, \(X\) is position, and \(\kappa_i\) are actual curvatures. Assume a connected full-dimensional core. Then \(A>0\): at a farthest point the tangential Hessian of \(|X|^2/2\) gives \(uA\ge I\); the smallest eigenvalue is a nonnegative viscosity supersolution of \((\mathscr D-1)\lambda_{\min}\le0\) by the Simons equation \(-\mathscr D A=(q-1)A+bA^2\). Indeed touch from below and use an attaining unit eigenvector extended by radial parallel translation in normal coordinates. The strong minimum principle propagates positivity. In a split case apply this argument only after removing flat factors.

For any \(C^1\) scalar fields \(w,h\) set \(z=sw+h\) and \(G=w^2 A-(z^2/d)A^{-1}\). Then
\[
\begin{split}
 E[\delta(qw^2-z^2)+b z^2(sx-H/d)]
 &=E\left[w^2 K-2w\langle\nabla h,\nabla s\rangle-|s\nabla w+\nabla h|^2\right]\\
 &\quad+\frac1d E\sum_{ijk}
 \left(\frac{z\nabla_k A_{ij}}{\sqrt{\kappa_i\kappa_j}}
                         -\delta_{ij}\partial_k z\right)^2.        \tag{173.1}
\end{split}
\]
Pair \(-\mathscr D A\) with G and integrate by parts. The direct part gives \(w^2|\nabla A|^2+2ws\langle\nabla w,\nabla s\rangle\); the inverse part gives the displayed square divided by d less \(|\nabla z|^2\), by \(\nabla A^{-1}=-A^{-1}(\nabla A)A^{-1}\). Expand z to obtain the identity. Thus no stability hypothesis was needed.

For \(h=0\), the pairing is exactly orthogonal to the radial direction, and
\[
 E[w^2 K]+\frac1d E\sum_{ijk}
 \left(\frac{w\nabla_k A_{ij}}{\sqrt{a_i a_j}}-\delta_{ij}\partial_k(sw)\right)^2
 =bE[w^2s^2(sx-H/d)]+E[s^2|\nabla w|^2].                            \tag{173.2}
\]
This converts a localized angular potential into a derivative bound; in particular \(sx-H/d\ge0\) by ordered correlation of \(\kappa_i,\kappa_i^2\). For \(w\equiv1\) the second term is \(E[s^2J_{\rm norm}]/d\), where
\(J_{\rm norm}=\sum_k\|A^{-1/2}(\nabla_k A-(\partial_k\log s)A)A^{-1/2}\|^2\).
Equivalently, with \(F=\log\det(A/s)\),
\[
 (\mathscr D+2\nabla_{\nabla\log s})F=b(ds x-H)-J_{\rm norm}-dK/s^2.
\]
Indeed \(\mathscr D\log\det A=d(1-q)-bH-\sum_k\|A^{-1/2}\nabla_k A A^{-1/2}\|^2\), and \(\mathscr D\log s=-\delta+K/s^2-|\nabla\log s|^2\). In the drift formula the measure is \(s^2 dE\); no unweighted log-determinant integral may replace it.

**Regularization and scope.** On a smooth semidefinite compact locus with \(s>0\) and no extra boundary term in the integration by parts, use \((A+\eta I)^{-1}\), \(\eta>0\). Formula (173.1) remains exact if the denominators in the square are replaced by \(\sqrt{(\kappa_i+\eta)(\kappa_j+\eta)}\) and the left side by
\[
 E\left[w^2 q\delta-\frac{z^2}{d}
 \left((q-1)\sum_i\frac{\kappa_i}{\kappa_i+\eta}
             +b\sum_i\frac{\kappa_i^2}{\kappa_i+\eta}\right)\right].
\]
At \(\eta\downarrow0\) the first sum tends to \(\operatorname{rank}A\), not necessarily d, and the second to H; dominated convergence applies to that side. Fatou suffices to retain a lower bound by the pointwise lower limit of the square. This is not a claim for singular hypersurfaces without regular-part cutoff estimates. Nor is (173.2) itself a comparison theorem: the angular forcing need not vanish on a limiting rank smaller than d.

## R174. A necessary transverse growth condition for a pointwise certificate

This is a separate obstruction to one particular proof design. Let \(A=\operatorname{diag}(\kappa,\kappa_2,\ldots,\kappa_d)\) where all entries except \(\kappa\) are fixed and positive. Suppose a \(C^1\) matrix multiplier G and vector of scalar tests f must satisfy \(\partial_\kappa G_{11}\ge|\partial_\kappa f|^2\) on this ray, as would follow from a pointwise Codazzi estimate tested on \(e_1^{\otimes3}\). Write \(G_i=G_{ii}\), and assume \(f(\kappa_0)=0,\ G_1(\kappa_0)=g_0>0\). Suppose a scalar calibration on \(\kappa\ge\kappa_0\) demands
\[
 (q-1)\langle G,A\rangle+b\langle G,A^2\rangle-(q+1)|f|^2\le O(1),
 \qquad q=|A|^2,\quad b\ge0.
\]
Then necessarily
\[
 \liminf_{\kappa\to\infty}\frac1\kappa
                   \sum_{i>1}\kappa_i(G_i)_-\ \ge g_0 .
\]
Indeed \(|f|^2\le(\kappa-\kappa_0)(G_1-g_0)\) by Cauchy. Subtracting this upper bound with the factor \(q+1\) leaves at least
\[
 [\kappa_0(q+1)-2\kappa+b\kappa^2]G_1
 +(q+1)(\kappa-\kappa_0)g_0
 -[q-1+b\max_{i>1}\kappa_i]\sum_{i>1}\kappa_i(G_i)_-
\]
for large \(\kappa\). The first term is eventually nonnegative. Division by \(\kappa(q-1+b\max_{i>1}\kappa_i)\) gives the claim. An empty transverse sum is understood as zero. The same conclusion holds with a bounded constant in place of the occurrence of 1 in \(q+1\) on the test side, or with \(o(\kappa^3)\) on the right.

For instance, positive radial calibration at an equal-curvature contact where all f vanish cannot remain valid on every ray with merely bounded transverse components. This does not apply to nonzero-offset tests without modification, to integrated admissible-jet estimates, or to nonuniform curvature hypotheses. It explains why a transverse inverse gauge is a plausible adjustment, not that this adjustment suffices.

## R175. Localized support budget and its exact radial ceiling

Use R173's setup, with \(u>0,\ U=Eu,\ \Lambda=1-Eq-b/U,\ S=\nabla\log s,\ Y=\nabla\log u\). Let w be a positive differentiable function of s, \(\ell=sw'(s)/w(s)\), and let a be a nonnegative constant. Then
\[
\begin{split}
 E\bigg[w^2 K/q+&\left(a-\frac{(sw w'-w^2-a)^2}{w^2+a}\right)|S|^2+
 (w^2+a)\left|Y-\frac{\ell w^2}{w^2+a}S\right|^2\bigg]\\
 &= b E[w^2(sx-1/u)]+a\big[\Lambda-b(E(1/u)-1/U)\big].          \tag{175.1}
\end{split}
\]
Indeed the two scalar log drifts are \(\mathscr D\log s=-\delta+K/q-|S|^2\), \(\mathscr D\log u=1-q-b/u-|Y|^2\). Take the first less the second with weight \(w^2\), add \(aE|Y|^2\), and complete the square. In particular \(w=s\) gives
\[
 E[K+a|\nabla s|^2/(q+a)]\le b E[s^3x-q/u]+a\Lambda.
\]
The universal coefficient on \(|S|^2\) in (175.1) cannot exceed a even at a single fixed s, with equality precisely at \(sw w'=w^2+a\). Consequently paying a tiny fraction of \(\Lambda\) cannot buy arbitrary radial gain by this pointwise completion. The Jensen saving may be important in integrated applications.

For localization take \(c(s,x)\) arbitrary \(C^1\), and g any \(C^1\) scalar field. A more flexible equality is
\[
 E[c|\nabla A|^2+s\langle\nabla c,\nabla s\rangle-|\nabla g|^2
       -(q-1)(qc-g^2)-b(s^3xc-g^2/u)]
             =-E|\nabla g-g Y|^2 .                                  \tag{175.2}
\]
It follows by pairing Simons with \(c A\), and integration by parts against \(g^2\) in the \(\log u\) equation. Thus the localized expression on the left can be added as a nonpositive integrated quantity without any global centering price. For \(c=w(x)^2,\ g=w(x)\sqrt{q+L},\ L\ge0\), the gradient terms reduce to
\[
 w^2 K + w^2 \frac L{q+L}|\nabla s|^2-(q+L)|\nabla w|^2,
\]
while the algebraic price (that subtracted on the left) is \(w^2[L(1-q)+b(s^3x-(q+L)/u)]\). There is an angular derivative cost, not merely a free gain. The identity holds with H in place of u and \(q/H\) in place of \(1/u\), by tracing Simons. Another pure trace localization is
\(E[c(H)((q-1)H+bq)]=E[c'(H)|\nabla H|^2]\le0\)
for nonincreasing c. These are calibrated identities only; no uniform contact comparison follows without paying the derivative and pressure terms.

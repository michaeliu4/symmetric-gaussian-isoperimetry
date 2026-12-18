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

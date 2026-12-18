# R124–125. Covariance-free clipped curvature cuts with local support

For a smooth compact centrally symmetric convex stationary core with \(H=u-b,\ b>0,\ u>0\), use its ordinary even volume stability. The statement is valid for smooth test fields and by approximation for the Lipschitz spectral hinges used below; no lower eigenvalue of \(A\), free line, or a global contact sign is required. Write \(X=x-u\nu\), \(q=\operatorname{tr}A^2\), \(D_\gamma=\Delta_\Sigma-X\cdot\nabla_\Sigma\) and \(L=D_\gamma+1+q\); \(E\) is normalized Gaussian boundary averaging. The derivative \(d\) acts on ambient matrix entries, and \(\nabla\) denotes intrinsic covariant differentiation. For any even symmetric tangential \(W\), set \(V_W=\operatorname{div}_{\gamma,\Sigma}W-\operatorname{tr}(WA)\nu\), the row-wise weighted divergence of the tangent fields \(W e_i\) in an ambient orthonormal basis. Then \(E[V_W\nu^\top]=-E WA\) by integration by parts using \(d\nu=A\).

Two estimates used below are recorded here for replay. If \(Z=(cI-A)_+\) is the tangent positive-part hinge at constant \(c\), testing the intrinsic Simons identity \(D_\gamma A=(1-q)A-bA^2\) and using firm nonexpansiveness of the positive-cone projection gives
\[
 E|\nabla Z|^2\le E\sum_i \kappa_i(1-q-b\kappa_i)z_i,\qquad z_i=(c-\kappa_i)_+.
\]
For any positive weight \(v\), a weighted integration by parts and the curvature commutator give the divergence-square identity for a tangent vector \(Y\):
\[
 E v(\operatorname{div}_{v\gamma}Y)^2=
 E v\left[\sum_{ij} (\nabla_i Y_j)(\nabla_jY_i)
 +(I-bA-A^2-\nabla^2\log v)(Y,Y)\right].
\]
Apply to \(Y=Ze_i\) and sum. Variation of the ambient basis projection gives an extra \(\operatorname{tr}(Z^2A^2)\), canceling the \(-A^2\) term. The remaining crossed derivative term is at most \(|\nabla Z|^2\) by Cauchy. Also \(\operatorname{div}_{v\gamma}(Ze_i)=(V_{vZ})_i/v\), yielding
\[
 E|V_{vZ}|^2/v\le E v\big\{\operatorname{tr}\big(Z^2(I-bA-\nabla^2\log v)\big)+|\nabla Z|^2\big\}.
\]
For constant weight this is the only part of the R123 Bochner price used in R124. All matrix pairings below are Frobenius products.
 
## R124. Removing the unknown centering matrix entirely

Assume R120 and ordinary even stability. Let Z and W be even symmetric Lipschitz tangential operators, commuting with A. Write \(Z^\circ=Z-(\operatorname{tr}Z)I_n/n\) for the **ambient** trace-free part. With \(V_W=\operatorname{div}_{\gamma,\Sigma} W-k_W\nu,\ k_W=\operatorname{tr}(WA)\), the tensor
\[
 J_W=WA+\tfrac12(V_W\nu^\top+\nu V_W^\top)
\]
is mean-zero by R123 and is pointwise trace-free. Its squared norm is \(|WA|^2+(|V_W|^2+k_W^2)/2\). Moreover \(Z:J_W=\operatorname{tr}(ZWA)\) because Z annihilates the normal. Thus the cost of the angular normal row can be retained even when the (unknown, possibly anisotropic) mean of Z itself is large.

For every smooth even \(f>0\) with \(L f>0\) on the core,
\[
 \left(E\frac{\operatorname{tr}(ZWA)}{f}\right)^2
 \le E\!\left[|dZ^\circ|^2+\frac{D_\gamma f}{f}|Z^\circ|^2\right]\,
      E\!\left[\frac{|WA|^2+(|V_W|^2+k_W^2)/2}{f L f}\right].             \tag{124.1}
\]
Indeed apply stability to \(f(F-C)\) with \(F=Z^\circ/f\), \(C=E[fF]/Ef\). By integration by parts \(E fL f |F-C|^2\le E f^2|dF|^2\); the latter equals the first factor. Apply weighted Cauchy to \(E(F-C):J_W\), which equals the left-hand pairing. Choosing \(f=1\) leaves denominator \(1+q\); \(f=u\) uses \(D_\gamma f/f=1-q-b/u,\ Lf=2u-b\), so that the denominator no longer involves curvature. For \(f=u,\ W=uZ\) the left side is \((E\operatorname{tr}(AZ^2))^2\); on the right one uses \(V_{u Z}/u=V_Z+Z AX/u\).

Here is one direct derivative-free signed consequence. Suppose \(u\ge h>b\). Let \(Z=(cI-A)_+\) for constant \(c>0,\ z_i=(c-\kappa_i)_+\), and put
\[
 M_0=\sum_i \kappa_i z_i^2,\quad
 M_1=\sum_i \big[(2\kappa_i^2-b/u)z_i^2+c(1-q)z_i-b\kappa_i^2 z_i\big],
\quad
 M_2=\sum_i\big[(2\kappa_i^2+1-b\kappa_i)z_i^2+
                     \kappa_i(1-q-b\kappa_i) z_i\big]+(\sum_i\kappa_i z_i)^2 .
\]
For every real \(\lambda\) one has
\[
 E\left[M_1-2\lambda M_0/u+
               \frac{\lambda^2 M_2}{2h(2h-b)}\right]\ge0.                \tag{124.2}
\]
Use \(f=u,\ W=Z\) in (124.1). Dropping the trace-free restriction in the first factor increases that factor because the removed trace energy is a square \(E u^2|d(\operatorname{tr} Z/u)|^2/n\). R122 bounds \(E|\nabla Z|^2\) by \(E\sum\kappa_i(1-q-b\kappa_i)z_i\); including \(2|AZ|^2\) and the ground-state term now gives the upper bound \(E M_1\). R123 with the same derivative bound yields \(E M_2/[2h(2h-b)]\) for the second factor, after bounding the denominator in the original nonnegative integrand, **not** under the signed integral. Complete the square. This inequality keeps only scalar spectral moments and is valid at every threshold c; it does not by itself exclude contacts.

## R125. Retaining local support in the divergence bound

The minimum support denominator in (124.2) is optional. Keep c constant, \(Z=(cI-A)_+\), and choose \(W=v Z\) in (124.1), where \(f=u,\ v=u(2u-b)>0\). Write \(z_i,M_0,M_1,M_2\) as before, \(a=d-uH,\ G=|X|^2\), \(v'=4u-b,\ v''=4\). Then
\[
 \begin{aligned}
 M_3={}&v M_2+\frac12[v'(H-u q)+v'' |AX|^2]|Z|^2\\
       &-v'\sum_i z_i^2\kappa_i(1-u\kappa_i)
       +\left[\frac{(v')^2}{v}-v''\right]|ZAX|^2
       -\tfrac13\left[v'(a-G)+v'' A(X,X)\right]\sum_i z_i^3,\\
 &\qquad E\left[M_1-2\lambda(2u-b)M_0+\tfrac12\lambda^2 M_3\right]\ge0
                  \qquad(\lambda\in\mathbb R).
 \end{aligned}
\]
In fact the first factor in (124.1) is still bounded above by \(E M_1\). To bound the second factor use R123 with the **changed surface measure** \(v\,d\gamma_\Sigma\), without normalization. The rows now have divergence \(V_{vZ}/v\), and the Bakry–Émery Ricci tensor acquires \(-\nabla^2_\Sigma\log v\). Consequently
\[
 E |V_{v Z}|^2/v\le E\,v\,[\operatorname{tr}(Z^2(I-b A-\nabla_\Sigma^2\log v))+|\nabla Z|^2].
\]
Testing the Simons equation by \(v Z\) as in R122 yields
\[
 E v|\nabla Z|^2\le E v\sum_i\kappa_i(1-q-b\kappa_i)z_i
                 +\tfrac12 E (D_\gamma v)|Z|^2,
\]
since \(Z:\nabla A=-\nabla|Z|^2/2\) almost everywhere. Finally
\[
 v\nabla_\Sigma^2\log v
  = v'(\nabla_X A+A-u A^2)
     +(v''-(v')^2/v)(AX)\otimes(AX).
\]
Here the Codazzi identity enters through the support Hessian. In the term involving \(\nabla_X A\), use
\(\operatorname{tr}(Z^2\nabla_X A)=-X\cdot\nabla(\sum z_i^3)/3\);
integration by parts gives the last term of \(M_3\) with the displayed negative sign. This proves \(E M_3/2\) bounds the second factor from above, and completing the square proves the cut. The gradient variables are geometric \(AX,A(X,X),G\) only; no curvature derivatives or spectral-support normalization remain. A fixed sign pointwise is not asserted.

**Internal check:** the coordinator independently checked the ambient trace projection, dual weighted Cauchy pairing, the clipped Simons inequality, the weight change and the final local Hessian/divergence sign. This is a geometric constraint for contact analysis, not an exclusion of a new effective rank.

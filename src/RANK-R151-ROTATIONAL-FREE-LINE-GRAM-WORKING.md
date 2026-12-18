# R151. A rotational odd Gram identity, with a mixed angular rebate

This is a **necessary** estimate, not a nonroundness exclusion. Assume a smooth compact centrally symmetric stationary hypersurface in dimension \(d+1\), \(H=u-b,\ u=x\cdot\nu,\ A=\nabla\nu\) extended by zero on the normal. Use Gaussian perimeter probability E, \(q=p_2,\ p_j=\operatorname{tr}A^j,\ X=x-u\nu,\ G=|X|^2,\ t=|x|^2,\ \Pi=I-\nu\nu^\top\), and Gaussian tangential drift \(\mathscr D\). Suppose moreover that the odd free-line form
\[
 Q_1(Y)=E(|\nabla Y|^2-q|Y|^2)
\]
is nonnegative for all odd fields with ambient components. This holds for actual dimension-free minimizers by using the even mean-zero variations \(yY_i(x)\) after adding one independent standard Gaussian coordinate y, then taking the cylinder second variation and summing; odd symmetric cutoffs in y converge in Gaussian \(H^1\). It is not assumed available for arbitrary prescribed-ambient minimizers.

For any real c set
\[
 \begin{split}
 \mathcal A_c&=E G\,[2p_4+(b-4c)p_3+c^2(1+q)]\\
 &\quad+E [u(t-d-bu)-A(X,X)]\,[\tfrac23 p_3+\tfrac{b-4c}{2}q],\\
 J&=E u[b G-2A(X,X)],\\
 D_c&=E\, X^\top(2A-b\Pi)(A+(b-c)\Pi)X .
 \end{split}
\]
Then
\[
 \boxed{\quad
 \begin{pmatrix}
 \mathcal A_c&-J-D_c\\
 -J-D_c&d J
 \end{pmatrix}\succeq0,\qquad
 \mathcal A_{3b/2}\ge \tfrac8d E|(A-\tfrac b2\Pi)X|^2 .\quad}           \tag{151.1}
\]
Only smooth integration identities and the odd form are used.

## 1. Bochner and cancellation

For \(1\le i<j\le d+1\) take \(K=e_j\otimes e_i-e_i\otimes e_j\), and the even rotational null function \(f=\nu\cdot K x=x_i\nu_j-x_j\nu_i\); indeed \(\mathscr D f=-(1+q)f\) by the drifts of x and \(\nu\). Let \(Y_K=\nabla f+c f\nu\). Gaussian Bochner uses \(\operatorname{Ric}_\gamma=\Pi-bA-A^2\); the ambient gradient of the tangent field \(\nabla f\) has squared norm \(|\nabla^2f|^2+|A\nabla f|^2\). Thus
\[
 Q_1(\nabla f)=E[(bA+2A^2)(\nabla f,\nabla f)]-\tfrac12 E f^2\mathscr D q,
\]
since \(E[(\mathscr D f)^2-(1+q)|\nabla f|^2]=E f\nabla q\cdot\nabla f\).
Also \(Q_1(\nabla f,f\nu)=-2E A(\nabla f,\nabla f)\) and
\(Q_1(f\nu)=E|\nabla f|^2=E(1+q)f^2\).
Summing over the skew basis (not Frobenius-normalized) gives
\[
 \sum f^2=G,\qquad
 \sum(\nabla f)^{\otimes2}=(\Pi-uA)^2+G A^2-(AX)^{\otimes2}=:M.
\]
Indeed \(\nabla f=A Kx-K\nu\), \(K\nu\) is tangent, and the covariance of \(\Pi KX\) with \(K\nu\) sums to zero.

Write \(B=\Pi-uA\); then \(\nabla X=B,\ \nabla u=AX,\ \nabla G=2BX\).
The divergence identities \(\operatorname{div}_\gamma A=0,\ \operatorname{div}_\gamma A^2=\nabla q/2\) give
\[
 E\operatorname{tr}(A M)=E[G p_3+\tfrac12u X\cdot\nabla q],\qquad
 E[\operatorname{tr}(A^2 M)-G\mathscr D q/4]
 =E[G p_4+\tfrac13u X\cdot\nabla p_3].
\]
Indeed for \(j=1,2\), contract \(A^j\) with
\(\nabla(BX)=B^2-(AX)^{\otimes2}-u\nabla_X A\), using full Codazzi. At \(j=2\) the divergence adds \(-E\nabla q\cdot\nabla G/4\), cancelling the Bochner term. Since \(\operatorname{div}_\gamma(uX)=A(X,X)+u(d-t+bu)\), the claimed \(\mathcal A_c=\sum Q_1(Y_K)\) follows.

## 2. Trace projection

The vector \(ux\) satisfies \((\mathscr D+q)(ux)=(2A-b\Pi)X\), so \(Q_1(ux)=J\) and \(\sum Q_1(Kux)=dJ\). For every tangent vector v,
\[
 \sum Y_K\cdot K v=((H+c)X-AX)\cdot v .
\]
This follows by writing \(Y_K=A Kx-K\nu+c\nu(\nu\cdot Kx)\); the first term pairs with \(Kv\) to give \(H X\cdot v-AX\cdot v\), the second has zero sum, and the third contributes \(cX\cdot v\). Since \(H=u-b\), the mixed term with \(Kux\) is
\[
 \sum Q_1(Y_K,Kux)
   =E[((H+c)\Pi-A)X\cdot (b\Pi-2A)X]=J+D_c .
\]
The Gram matrix in (151.1) uses **\(-Kux\)** in the second column. At \(c=3b/2\), \(D_c=2E|(A-b\Pi/2)X|^2\ge0\). Using \((J+D_c)^2\ge4JD_c\) yields (151.1) if \(J>0\); when \(J=0\) the mixed term vanishes.

An equivalent alternate normalization is
\[
 Q_1(\varphi(u)X+h(u)\nu)=
 E\frac{\varphi^2}{u}[bG-2A(X,X)]+E G|AX|^2(\varphi/u-\varphi')^2
\]
when \(u>0,\ h'=2\varphi\). Indeed the tangential part of \((\mathscr D+q)X\) is \(((q-1)\Pi-2A^2)X\), \(Q_1(h\nu)=E|\nabla h|^2\), and \(Q_1(\varphi X,h\nu)=-2E\varphi h'|AX|^2\). Integrate \(1-q=(\mathscr D u+b)/u\) by parts. At \(\varphi=u\) this gives J; at \(\varphi=1\) it gives the strengthened trace \(E(1-q)G\ge 2E|AX|^2\).

**Limitation.** Near a sphere, replacing \(p_3,p_4\) by their constant values at \(a=1/U\) and their first derivatives by the scalar tangent in H formally gives, after minimizing in c, the expression \(a^2(EG)(1+r)(bU-2r)\) with \(r=E[u A(X,X)]/EG\) for \(EG>0\) (neglecting \(O(a^2)\) relative spherical normalization terms). This leading sign is already implied by J up to the mean-weight discrepancy \(E u G-U EG\). The full anisotropy, radial covariance and trace projection are essential; a first-order approximation alone supplies no contradiction. No sign of \(\mathcal A_c\) *from above* in the desired regime is asserted.
## 3. Strict directional lower block off spheres

Assume in addition this is a smooth compact convex body with nonempty interior and \(b>0\). At any nonround such boundary, the block \(Q_1(ux)\) is **positive definite**: for every unit vector e, \(Q_1(u x_e)>0\), where \(x_e=x\cdot e\). Only the pressure convention, smooth convex stationary splitting and odd stability are used. (The trace assertion \(J>0\) even avoids splitting, as explained below.)

Indeed a vanishing entry \(Q_1(u x_e)=0\) implies \((\mathscr D+q)(u x_e)=0\) by polarization on odd tests, since the image remains odd. Thus
\[
 \nabla w\cdot\nabla x_e=0,\qquad w=u-\tfrac b4 t.
\]
By strict convexity the height \(x_e\) has unique maximum and minimum, the only critical points on the boundary. Every positive gradient trajectory excluding the minimum converges to the maximum: it is precompact, the height increases, and all limit points are critical. Consequently w is constant by invariance on each trajectory and continuity.

For completeness, strict positive curvature here follows also by the tensor strong minimum principle applied to \(\mathscr D A=(1-q)A-bA^2\) on the compact connected convex hypersurface. An elementary version suffices: the continuous minimum eigenvalue \(\kappa\ge0\) is a supersolution of \((\mathscr D-1)\kappa\le0\) in the lower-test sense, as follows by taking a smooth local unit tangent extension of a minimizing eigenvector, covariantly stationary at the point. Its contraction with A touches \(\kappa\) from above; the first derivatives of the extension vanish and normalization kills the second-derivative contraction. If the zero set were nonempty and not the whole surface, take a small geodesic ball in the positive set tangent to the zero set at a point z (center y sufficiently close to it, radius r its distance). On the closed annulus \(r/2\le d_y\le r\), a sufficiently small positive multiple of \(e^{-M d_y^2}-e^{-M r^2}\) lies below \(\kappa\): choose M large for strict positivity under \(\mathscr D-1\), and compare on the two boundary spheres and at any hypothetical negative interior minimum of the difference by the lower-test inequality. At z the same barrier, negative just outside, now touches from below, a contradiction. A farthest pole has all principal curvatures at least the reciprocal radius, ruling out an everywhere zero \(\kappa\).

Finally \(w\) constant is impossible off spheres even without the strict-positivity argument. It already forces unique support points, since t would be constant on each face and a nontrivial straight segment cannot lie on a sphere. Thus the support function u on the unit sphere is \(C^1\) with \(\nabla_S u=X\). Put \(h=u-2/b\); then
\[
 |\nabla_S h|^2+h^2=t-4u/b+4/b^2=C .
\]
A nonconstant h attains both \(\pm\sqrt C\). The functions \(\arcsin(h/\sqrt{C+\epsilon})\) are 1-Lipschitz for every \(\epsilon>0\); letting \(\epsilon\downarrow0\) forces the maximum and minimum to be separated by angular distance at least \(\pi\), impossible since h is even. Hence u is constant, which gives a sphere. For the trace-only assertion, \(J=0\) already gives \(\nabla w=0\) by all the polarized equations, independent of the strong minimum principle.

A consequence in the nonround case is the strictly positive weighted shape deficit
\[
 0< E u\,[b G-2A(X,X)],\qquad G=|X|^2 .
\]
In particular the principal curvature must fall strictly below \(b/2\) at some point with nonzero X. No uniform positive margin or reverse integrated bound is inferred.

# R144. A gap for the next odd drift eigenvalue and the parallel-sum price

Keep R138's smooth compact convex ordinary stable setting. Here \(\lambda_1\le\lambda_2\le\cdots\) list the eigenvalues of \(-D_\gamma\) on **odd** scalar functions with multiplicity, not those of the odd free-line stability operator. Write \(k_*=\max\kappa_i\) over the surface and
\[
 c=(b+k_*)/4,\quad
 \sigma_*=\sqrt{1+c^4/4}-c^2/2>0 .
\]
Then
\[
 \lambda_n<1,\qquad \lambda_{n+1}\ge1+\sigma_* .                     \tag{144.1}
\]
There is no extra Gaussian coordinate assumption. With
\[
 V_x=I-M+bT-TM^{-1}T,\quad B_0=MT^{-1},\quad
 h=\nu-B_0x,\quad G=Ehh^\top=B_0 V_x B_0^\top ,
\]
every nonround core satisfies the stronger matrix version of \(S\succeq0\):
\[
 \boxed{\quad
 S\succeq\left[(\sigma_* G)^{-1}+(bMT^{-1}M)^{-1}\right]^{-1},
 \qquad M-N\preceq bM[T+(\sigma_*/b)V_x]^{-1}M .
 \quad}                                                             \tag{144.2}
\]
The two forms are equivalent. In particular the S95 input \((1-Q_0)/b\le\operatorname{tr} MT^{-1}M\) can be sharpened to \((1-Q_0)/b\le\operatorname{tr} M[T+(\sigma_*/b)V_x]^{-1}M\). One may use any lower bound \(0<\sigma\le\lambda_{n+1}-1\) in place of \(\sigma_*\). In (144.1)–(144.2) an explicit upper bound \(L_*-b\) on \(k_*\) is available from R142, but can be wasteful.

**Proof.** For odd f write \({\cal H}(f)=E(|\nabla f|^2-f^2)\). The negative n-plane \(x\cdot v\) has \({\cal H}(x\cdot v)=-b v^\top T v\). Conversely \(E f\nu=0\) implies \({\cal H}(f)=Q(f\nu)\ge0\) by the centered even row test. For (144.1) use a different centering: in the first \(n+1\) odd modes take a nonzero combination f with \(E[\nabla f+c f\nu]=0\), only n linear constraints. Then ordinary even stability and weighted Bochner give
\[
\begin{split}
 0\le Q(\nabla f+c f\nu)
  &=E\{(D_\gamma f)^2-(2-c^2)|\nabla f|^2-c^2f^2\}\\
  &\quad+E[(2A^2+(b-4c)A-qI)(\nabla f,\nabla f)].
\end{split}
\]
In fact the gradient term alone uses \({\rm Ric}_\gamma=I-bA-A^2\) plus one ambient normal slot, \(Q(\nabla f,f\nu)=-2 E A(\nabla f,\nabla f)\), and the last pure term is \({\cal H}(f)\). The matrix remainder is nonpositive, since \(2\kappa_i^2-q\le\kappa_i^2\le k_*\kappa_i\). Thus the quadratic \(\lambda^2-(2-c^2)\lambda-c^2\) must be nonnegative at some occupied mode, proving the bound. More generally, replacing c by any real constant and adding \(\inf_{x,i}(q-2\kappa_i^2+(4c-b)\kappa_i)\) to the coefficient \(2-c^2\) gives another valid positive-root bound when the root exists.

For the parallel sum, write f with \(E f\nu=0\) uniquely as \(f=f_H+x\cdot v\), with \(f_H\) orthogonal to the first n odd modes. Indeed the projection of the negative n-plane onto those modes is injective, hence onto. Since \(\mathcal H(f,x\cdot v)=-b E f\nu_v=0\),
\[
           \mathcal H(f)=\mathcal H(f_H)+b v^\top T v
                  \ge \sigma_* E f_H^2+b v^\top T v .
\]
Therefore for any odd g,
\[
 (E f g)^2\le\mathcal H(f)\left[
         E g^2/\sigma_*+(E gx)^\top T^{-1}(E gx)/b\right].
\]
Take both f and g to be arbitrary linear combinations of the entries of h. These entries are orthogonal to \(\nu\); their Gram for \({\cal H}\) is S, and \(E h x^\top=-G B_0^{-\top}\). The matrix G is positive definite by R138 since \(E h_e^2=0\) would give \(e^\top S e=0\). Consequently
\[
 G S^{-1}G\preceq G/\sigma_*+G M^{-1} T M^{-1} G/b.
\]
Inverting proves the first assertion of (144.2). Congruence by \(B_0^{-1}\) turns the right hand side there into the parallel sum of \(\sigma_* V_x\) and \(bT\), i.e.
\(bT-bT[T+(\sigma_*/b)V_x]^{-1}T\), giving the second assertion. Although this is a strictly stronger reciprocal input whenever the shape is nonround, neither it nor (144.1) alone yields classification.

**Internal review.** The coordinator checked the parity and codimension of the centered Bochner family, negative coordinate plane, orthogonal decomposition by the odd spectrum, and the matrix parallel-sum congruence. The improved reciprocal input remains a necessary condition, not a half-cusp or moderate-pressure exclusion.

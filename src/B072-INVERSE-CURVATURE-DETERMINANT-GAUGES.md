# B072. Determinant gauges for strictly convex compact cores

These are analytic identities, not estimates sufficient to close any knot. Combining them with a cutoff without paying for the new gradient terms remains open.

Let a smooth compact connected convex hypersurface satisfy \(H=u-b\) with \(b>0\), using \(A=d\nu\) nonnegative and Gaussian drift \(\mathscr D\). In fact \(A\) is positive definite. At a point maximizing \(|x|^2\) one has \(I-uA=\tfrac12\operatorname{Hess}_\Sigma(|x|^2)\preceq0\), implying \(A\succ0\) there. At any point, a smooth field obtained by parallel extension of a minimum eigenvector gives a local upper test for \(\lambda_{\min}\): the first derivatives of the vector vanish at the point and the unit constraint kills its diagonal second derivative. By the tensor equation \(\mathscr D A=(1-|A|^2)A-bA^2\) this is the usual viscosity supersolution \(\mathscr D\lambda_{\min}\le(1-|A|^2)\lambda_{\min}-b\lambda_{\min}^2\). The strong minimum principle for nonnegative supersolutions (subtract a fixed large bounded zeroth-order coefficient if needed) and the positive point imply strict positivity everywhere. In particular inverse tests below are smooth on the compact factor.

Use \(d=\dim\Sigma,\ s=|A|,\ q=s^2,\ x=\operatorname{tr}(A/s)^3\), \(K=|\nabla A|^2-|\nabla s|^2\). Put
\[
 \begin{split}
 J&=\sum_i|A^{-1/2}(\nabla_i A)A^{-1/2}|^2,\quad
 F=\log\det(A/s),\quad g=\nabla\log s,\\
 J_0&=\sum_i|A^{-1/2}(\nabla_i A-g_i A)A^{-1/2}|^2 .
 \end{split}
\]
Direct differentiation of \(\log\det A\) gives the first identity; subtraction of \(d\log s\), using \(J=J_0+2g\cdot\nabla F+d|g|^2\), gives the second:
\[
 \mathscr D\log\det A=d(1-q)-bH-J,\qquad
 (\mathscr D+2g\cdot\nabla)F=b(d s x-H)-J_0-dK/s^2 .
\]
Recorded equivalent non-exact tensor pairing (Reflections): use \(G=A-(q/d)A^{-1}\). It is orthogonal to A, and in a principal frame integration by parts gives \(\langle DG(\nabla A),\nabla A\rangle=K+s^2J_0/d\), for \(DG[B]=B-\tfrac{2}{d}\langle A,B\rangle A^{-1}+\tfrac qd A^{-1}BA^{-1}\). No normalized angular inverse moment is bounded a priori.

With perimeter probability expectation \(E\), \(U=Eu,\ Q=Eq,\ \Lambda=1-Q-b/U\), \(R-d/R=b,\ \Delta=R-U,\ W=E|x-R\nu|^2\) (here \(x\) in the norm denotes the position), the raw determinant identity gives
\[
 EJ=d\Lambda+b(W-\Delta^2)/U .
\]
The normalized identity gives
\[
 E(K+s^2J_0/d)=bE s^3\left(x-\frac{H}{ds}\right) .
\]
For any smooth scalar cutoff \(v\), the localized equality has an additional right side \(d^{-1} E[s^2\nabla(v^2)\cdot\nabla F]\) on testing the normalized identity by \(v^2\). It can be bounded by completing the square, since \(|\nabla F|^2\le dJ_0\):
\[
 E[v^2K-s^2|\nabla v|^2]\le bE[v^2 s^3(x-H/(ds))] .
\]
This last scalar budget by itself is weaker than the corresponding \(H/s\) budget since \(H^2\le d s^2\); the potential gain is the *unspent* positive inverse-angular quadratic form \(J_0\). It is not a uniform curvature-rank diagnostic: the determinant can be very negative near low eigenvalues.

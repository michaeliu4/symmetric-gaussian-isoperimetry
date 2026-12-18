# R143. Centered Hessians and the two orthogonal angular penalties

Retain the R138 hypotheses, assuming nonroundness for inverses. To distinguish the covariance from perimeter put \(P_\nu=I-M,\ A_*=T-bM=EA\). Define
\[
 B=A_*P_\nu^{-1},\quad B_0=MT^{-1},\quad
 C=A-B\Pi,\qquad C_0=A-B_0\Pi,\qquad N_3=E A^3 .
\]
These are ambient matrices. Then \(EC=0,\ R_0=E CC^\top=E CA=N-B A_*\succeq0\). Write
\[
 \mathcal R=E C A C_0^\top=N_3-BN-R_0 B_0^\top,\qquad
 \mathcal V=-E qC+2R_0 T^{-1}-2\mathcal R .
\]
An exact centered Schur estimate is
\[
\begin{split}
 E|\nabla A|^2\ \ge\
 &E\{(1+q)|C|^2-2|CA|^2\}\\
 &+4\|\mathcal R S^{-1/2}\|_F^2+
   \|\mathcal V (J_0-S)^{\dagger/2}\|_F^2.                     \tag{143.1}
\end{split}
\]
Here \(\nabla A\) is the intrinsic covariant derivative, \(S\succ0\) is R138's matrix, and \(\dagger/2\) is the positive square root of the Moore–Penrose inverse. The range condition \(\ker(J_0-S)\subseteq\ker\mathcal V\) holds as well. No sign is claimed for either mixed matrix \(\mathcal R,\mathcal V\), which need not be symmetric.

For clarity, the **summed** ambient derivative identity for any constant B is
\[
                    E|d C|^2=E|\nabla A|^2+2 E|C A|^2 .             \tag{143.2}
\]
Each row of C is the tangential gradient of the corresponding component of \(h=\nu-B x\). Intrinsic weighted Bochner with \({\rm Ric}_\gamma=I-bA-A^2\), plus the normal derivative cost \(E|CA|^2\), gives
\[
 E|dC|^2= E|D_\gamma h|^2-E|C|^2+b E\operatorname{tr}(C A C^\top)
                  +2 E|C A|^2 .
\]
Now \(D_\gamma h=-q\nu+B(x-b\nu)\),
\(E q\nu(x-b\nu)^\top=A_*-bN\) by integrating the normal drift against x, and
\(E(x-b\nu)(x-b\nu)^\top=P_\nu-b A_*\). The constant and B-dependent terms in the first three summands simplify to \(E(q^2-q+b\operatorname{tr}A^3)=E|\nabla A|^2\), by Gaussian Simons. This proves (143.2).

For the centered choice B in (143.1), one has
\([C,Z]=-2\mathcal R\) since \(C\nu=0\) and the tangential component of \(LZ\) is \(2C_0 A\); also \([C,X]=-2R_0,\ [C,I]=-E qC\). Hence \([C,Y+Z]=\mathcal V\). The centered families Z and \(Y+Z\) are Q-orthogonal, with Gram S and \(J_0-S\). Taking their Schur prices against C and using (143.2) yields (143.1).

**Dual radius operator.** There is a companion spectral sandwich using the centered curvature fit, rather than the normal fit \(B_0\). Set \(W=P_\nu^{-1/2}A_*P_\nu^{-1/2}\), similar to B, and \(c=b/(3-Q_0)\). Then
\[
 M\succeq W^2(W^2-bW+I)^{-1},\qquad
 W\succeq c(I+Q_0 M P_\nu^{-1}).                                      \tag{143.3}
\]
Indeed \(T M^{-1}T\preceq E xx^\top=P_\nu+bT\), or equivalently
\(A_* M^{-1} A_*+b A_*\preceq P_\nu\). Conjugate by \(P_\nu^{-1/2}\), then by \(W^{-1}\), and invert \(M^{-1}\preceq I+W^{-2}-bW^{-1}\) to get the first assertion. The second follows from \(T\succeq c(I+2M)\). In particular \(I-bW\succ0\) and
\[
 W\succeq c(I+Q_0 W^2(I-bW)^{-1}),
 \qquad 3z+1/z\le (3-Q_0)/b+b\quad(z\in{\rm spec}\,W).
\]
Thus W has the same enclosing interval as \(T^{-1/2}MT^{-1/2}\) in S95, not necessarily the same eigenvalues. The identity \(E|C|^2=Q_0-\operatorname{tr}(P_\nu W^2)\) links this second sandwich directly to (143.1). The upper price still involves \(E|\nabla A|^2\) and potentially concentrated curvature; no nonround core exclusion is deduced.

**Internal review.** The coordinator checked the weighted Bochner derivative and matrix-order cancellations, orthogonal row Gram prices and kernel condition, and both matrix inversions without a commutation assumption. This is a geometric penalty, not an exclusion; the upper derivative budget is still missing.

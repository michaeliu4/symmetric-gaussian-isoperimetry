# S98e. A positive-definite pressure decomposition for ordinary centered stability

Use S98b notation on a smooth compact convex centrally symmetric stationary ordinarily even-stable core, \(n=d+1\ge3,\ H=u-b,\ b>0\). Let \(R=E A^2,\ M_\nu=\nu\nu^\top,\ N=E M_\nu,\ T=E x\nu^\top,\ U=E u\). For matrices of scalar tests \(f\) define
\(Q_\Sigma(f)_{ik}=\sum_j Q(f_{ij},f_{kj})\), where \(Q(f,g)=E[\nabla f\cdot\nabla g-(1+q)fg]\). Then
\[
\begin{split}
 W&=2R+\tfrac{b^2}2(N-N^2)-b(T-T^2/U)\\
  &=Q_\Sigma(x\nu^\top-uT/U)
     +2E\left[A-uT/U+\tfrac b2(N+M_\nu)\right]^2\succeq0.        \tag{98e.1}
\end{split}
\]
The last term means the **expectation of the matrix square**; no commutation is assumed. Both displayed fields on the second line have mean zero. The first is an admissible even family, and the second is symmetric.

In fact for the Gaussian Jacobi operator \(\mathscr J=\mathscr D+1+q\) the product rule gives
\[
 \mathscr J(x_i\nu_j)=2A_{ij}+b\nu_i\nu_j,\qquad \mathscr J u=2u-b.
\]
Consequently \(Q_\Sigma(x\nu^\top)=-bT\), since \(A\nu=0\). With \(B=A+b M_\nu/2,\ C=B-E B-(u-U)T/U\), self-adjointness gives
\[
 Q(x_i\nu_j,u)=-2E[u B_{ij}],\qquad
 E[u x\nu^\top]-UT=E[(u-U)B]+\tfrac b2(T-UN).
\]
Insert the first identity, \(Q(u)=-2Eu^2+bU\), and \(E B^2=R+b^2 N/4\) in the expanded second line of (98e.1). The covariance terms cancel in their given matrix order, proving the equality.

If \(W\) has a null vector \(v\ne0\), then \(Cv=0\) pointwise. Contracting with the normal gives
\[
   (u/U)\,\nu^\top T v=(b/2)\nu^\top(I+N)v .
\]
Since \(u>0\), T is positive definite and all unit normals occur, the two linear forms have the same kernel and are proportional. Thus u is constant wherever \(\nu^\top Tv\ne0\). The support function of a compact convex body is continuous in the normal; hence it is constant on the whole unit sphere, so the core is round. For radius r, \(r^2=d+br\) and
\[
 W=\frac d{n^2}\left(\frac{2n}{r^2}+\frac{b^2}2-br\right) I .
\]
The scalar in parentheses times \(2r^2\) equals
\((2-br)(2n+br)\). Thus W is positive definite except on the pressure-edge sphere \(br=2\).

## Shift and covariance reserves

For every real \(\zeta\), let \(P=T-\zeta N,\ C_\zeta=C-\zeta(M_\nu-uN/U)\). The same square completion gives
\[
 Q_\Sigma\big((x-\zeta\nu)\nu^\top-uP/U\big)+2E C_\zeta^2
        =W+\zeta^2(R+N-bN^2/U).
\]
Indeed \(Q_\Sigma(M_\nu)=R-N\), the cross matrix between \(x\nu^\top\) and \(M_\nu\) is \(-bN\), and \(Q(M_\nu,u)=E[(b-2u)M_\nu]\) componentwise. The absence of a linear term gives an exact polarization. There is also a quantitative correction from the dilation alone. Write \(V=\operatorname{Var}u,\ \Delta=(1-Eq)U^2-bU-2V\ge0\). Then
\[
 Q(x\nu^\top-uT/U,\,1-u/U)=2E[(u-U)C]/U .
\]
For \(\Delta>0\), Schur complementation in the centered dilation and row-wise Cauchy (if \(V>0\)) give
\[
    W\succeq 2E C^2 + (4/\Delta)\big(E[(u-U)C]\big)^2
      \succeq (2/V+4/\Delta)\big(E[(u-U)C]\big)^2 .
\]
If \(\Delta=0\) the covariance vanishes by positivity of each two-by-two Gram. This is a necessary matrix inequality. On its own it imposes no exclusion of the small-pressure half-mass sector, and it is not used to assume a finite supporting tilt at a profile corner.

**Internal review.** The coordinator checked the noncommuting square completion, shift with zero linear term, normal contraction at equality, and the centered dilation Schur term. This is conditional on the ordinary stability assumptions in the statement.

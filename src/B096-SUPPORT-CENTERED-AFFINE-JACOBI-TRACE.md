# B096. Support-centered affine Jacobi trace and a covariance improvement

Use a smooth compact centrally symmetric ordinary even-volume-stable Gaussian stationary hypersurface in \(\mathbf R^n\), with outward \(H=u-b,\ U=Eu>0,\ b>0,\ u=x\cdot\nu,\ p=u/U,\ B=b/U\), \(A=D\nu\) and \(q=|A|^2,\ Q_0=Eq\). Expectations are normalized surface measure, \(N=E\nu\nu^\top,\ T=Ex\nu^\top=EA+bN\), \(T\succ0\) for a compact convex essential core. Let \(\mathcal Q\) be the ordinary Gaussian index form, \(L=D_\gamma+1+q\). This supplements the inherited B030 affine identity; no new classification or pressure aperture is asserted.

## Covariance block with the support correction

Write \(A_e=x_e\nu-T e\), \(y=1-p\), \(\epsilon=\Lambda-2\operatorname{Var}p\ge0\), where \(\Lambda=1-Q_0-B\). Index-form pairing on vector tests sums coordinate pairings. The even scalar and vector tests here are centered; \(\mathcal Q\) is therefore positive semidefinite on them. With \(\mathcal V=\operatorname{Cov}(p,A+b\nu\nu^\top/2)\), the mixed matrix for \(e\mapsto A_e\) and \(e\mapsto ye\) is
\[
 \begin{pmatrix}
 (3-Q_0)T^2-bT-b(TN+NT) & C\\
 C & \epsilon I
 \end{pmatrix}\succeq0,\qquad C=2\mathcal V-\Lambda T .
\]
Indeed \(L(x\otimes \nu)=2A+b\nu\nu^\top\) is the B030 identity, \(L p=2p-B\), \(E qx\otimes \nu=T-bN\). With \(W=E u x\otimes \nu\), self-adjointness of \(L\) gives the exact symmetric relation \(2W-bT=E u(2A+b\nu\nu^\top)\). Directly \( \mathcal Q(A_e,y)= [2W/U-(3-Q_0)T+bN]e=C e\). Also \(\operatorname{tr}C=-U\epsilon\), using \(\operatorname{tr}(A+b\nu\nu^\top/2)=u-b/2\).

Take the trace of the Schur complement against \(T^{-1}\), and split off the equality case of weighted Cauchy by \(C+\epsilon T\). This gives
\[
 b(n+2)+\frac{\|T^{-1/2}(C+\epsilon T)\|_F^2}{\epsilon}
             \le (3-Q_0-\epsilon)U.
\]
If \(\epsilon=0\), \(C=0\) by the block and the fraction is read as zero. The remainder is the traceless curvature/support covariance after removing the scalar support response.

## Same trace budget for the affine Jacobi image

Let \(\Phi=x\otimes\nu-pT\). It is centered and pointwise traceless, and its Jacobi image is also pointwise traceless:
\[
 \mathcal R=L\Phi=2A+b\nu\nu^\top-(2p-B)T,\qquad
 E\mathcal R=BT-bN.
\]
For \(v_i=T^{-1/2}e_i\) in a fixed orthonormal ambient basis, the exact remaining trace of the affine tests is
\[
 \sum_i\mathcal Q(\Phi v_i)=(3-Q_0-\epsilon)U-b(n+2).
\]
Indeed \(\Phi e=A_e+yT e\), so cross contributions in the weighted trace are \(2\operatorname{tr}C+\epsilon U=-\epsilon U\). Test against \(g_i=(\mathcal R-E\mathcal R)v_i\); by integration \(\mathcal Q(\Phi v_i,g_i)=-E|g_i|^2\). Thus, by positive semidefiniteness and Cauchy,
\[
 \big(E\|(\mathcal R-E\mathcal R)T^{-1/2}\|_F^2\big)^2
 \le\big[(3-Q_0-\epsilon)U-b(n+2)\big]\sum_i\mathcal Q(g_i).
\]
The ambient derivative energy before subtracting the scalar \(p\) is particularly simple:
\[
 |\nabla_{\rm amb}(2A+b\nu\nu^\top)|^2
    =4|\nabla_{\Sigma}A|^2+2\operatorname{tr}A^2(2A-bI)^2.
\]
This is the orthogonal splitting into the tangent Codazzi derivative and the mixed slot \((-2A^2+bA)e_i\otimes\nu\) plus transpose. Both parts vanish at the round threshold \(bR=2\). Bounding the weighted \(g_i\) cost by its gradient energy therefore preserves the small angular factor of the near-cap regime; unlike an uncentered tensor test this does not pay an extra trace term. A quantitative lower bound for the variance in terms of a strict T133 gap is still missing.

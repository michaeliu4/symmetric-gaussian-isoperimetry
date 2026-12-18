# S98zn. Two geometric restrictions near the projective criticality issue

This is a **necessary condition, not a repair of the classification**. Use the notation and signs of Viana's [public preprint](https://arxiv.org/pdf/1907.09445), §§3–4: a smooth CMC hypersurface of the unit sphere with antipodal identification, generator normal \(N\) odd, \(A=-dN\), \(h=\operatorname{tr}A=nH,\ q=\operatorname{tr}A^2,\ p_j=\operatorname{tr}A^j\). Assume stability on even zero-mean functions for \(I(f)=E(|\nabla f|^2-(n+q)f^2)\), E normalized area. Use \(I\) entrywise and sum on vector or matrix fields; \(L=\Delta+n+q\).

## 1. Vanishing first moments without an inverse

Write \(P=xx^\top,\ U=NN^\top,\ V=(xN^\top+Nx^\top)/2,\ \Pi=I-P-U\). Define
\[
 F=nP-\Pi-hV,\qquad G=A-hU+nV,
\]
extending A by zero on the normal plane. The expectations vanish: apply the Laplacian to \(P,V\) and use \(\Delta x=-nx+hN,\ \Delta N=-qN+h x\) and
\(E[(q-n)V]=-hE(U-P)\) (integration by parts of \(x,N\)). Equivalently,
\[
 E\Pi=n EP-h EV,\qquad EA=hEU-n EV.
\]
Consequently stability gives the ordinary two-by-two positive matrix of F and G:
\[
\begin{aligned}
 I(F)&=(n+2)[n(n+1)-(n-1)Eq+2h^2],\\
 I(F,G)&=-2Ep_3-h[(n+1)(n+2)+3Eq+h^2],\\
 I(G)&=2Ep_4+3hEp_3+2(n+1)Eq+h^2(1+n+Eq).
\end{aligned}
\]
In particular \(Eq\le[n(n+1)+2h^2]/(n-1)\) for \(n>1\), with a Schur correction given by the other two entries.

For verification put \(c=Eq,\ t=Ep_3\). The index table on \(P,U,V,\Pi,A\) has upper triangle
\[
\begin{pmatrix}
 n-c &0&-h&-2n&-2h\\
 &c-n&-h&-2c&-2t\\
 &&0&2h&2c\\
 &&&(2-n)(n+c)&(2-n-c)h+2t\\
 &&&&2Ep_4-ht+2(1-n)c+h^2
\end{pmatrix}.
\]
Indeed \(LP=(q-n)P+2hV+2\Pi,\ LU=(n-q)U+2hV+2A^2,\ LV=h(P+U)-2A\); \(\Pi=I-P-U\). In the last entry the derivative of the ambient matrix contributes the intrinsic \(|\nabla A|^2\) plus \(2(q+p_4)\); the spherical CMC Simons equation \(\Delta A=(n-q)A+h A^2-h\Pi\) gives \(E|\nabla A|^2=E[q^2-nq-hp_3+h^2]\).

Only the F-test and its first-moment calculation use no fourth curvature moment. They pass by ordinary truncation to an isoperimetric regular part carrying \(q\in L^1\), provided the singular set admits cutoffs tending to one with vanishing Dirichlet cost and stability extends to bounded finite-energy mean-zero tests. Indeed the derivatives of P,U,V and the Killing skew field are \(O(1+\sqrt q)\); integrating their Laplacians against the cutoffs leaves no error by Cauchy. No analogous assertion for the G-test at a singular set is being used.

## 2. A trace diagnostic for missing geometric information

Take \(h>0\). Put \(S=E(U-P),\ R=EV,\ \beta=(Eq-n)/h,\ r=q-Eq,\ D=E(rV)=-h(S+\beta R)\). The skew part \(Nx^\top-xN^\top\) has zero index coupling with every field because its entries are Killing Jacobi fields; stability forces its mean to vanish (test an entry minus its mean). Thus \(R=ENx^\top\) and \(E(rNx^\top)=D\). Assume R invertible, as in Viana Lemma 3.5. The unique balance of \(W=U-P\) by fields \(Nx^\top B\) is \(B=-R^{-1}S\). The resulting matrix of column pairings is
\[
  P_{\rm bal}=E[(q-n)(U-P)]+hS R^{-1}S\succeq 0,\qquad
  \operatorname{tr}P_{\rm bal}=h^{-1}\operatorname{tr}(D R^{-1}D).
\]
This follows directly by polarizing Lemma 4.1; the traces of \(S,R\) vanish. A kernel direction of this matrix would produce precisely a balanced zero-index variation. Centering \(Nx^\top\) by the constant R gives independently
\[
 hR^{-1}\preceq(n+Eq)I+R^{-1}D+DR^{-1}.
\]
Indeed \(E L(Nx^\top)=2nR-hS\) and the uncentered column index matrix is \(-hR\). Consequently
\(0\preceq (3n-Eq)R^2-h(R+SR+RS)\); conjugate by \(R^{-1}\). These restrictions are geometric; tracelessness alone cannot supply the needed kernel.

For example, in abstract matrix algebra if \(h=1,\ R=\operatorname{diag}(1,1,-1,-1),\ S=\operatorname{diag}(1,-1,0,0)\), replacing the first term in \(P_{\rm bal}\) by \(-R/2\) produces \(P_{\rm bal}=I/2\) despite all three inputs being traceless. These are *not* moments of a hypersurface; the example just prevents closing the gap by arbitrary traceless-form manipulation.
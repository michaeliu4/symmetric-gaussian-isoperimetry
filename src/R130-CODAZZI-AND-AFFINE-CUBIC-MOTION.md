# R130. Codazzi and affine cubic identities for positive-support stationary cores

Use the outward sign \(H=u-b\) and the notations \(u=x\cdot\nu,\ X=x-u\nu,\ q=|A|^2\), \(A=D\nu\) and normalized Gaussian boundary averaging \(E\). Set \(d=n-1\). The first identity needs no curvature sign or stability; the inverse-curvature identity uses strict positive curvature.

## R130. Exact Codazzi projections and the affine cubic tensor

For the first identity, only smooth stationarity with \(u>0\), compact without boundary, is needed. The second identity also assumes strict positive curvature. Neither uses stability. In this section write \(V=\nabla\log u=AX/u\) for a vector (not the scalar variance of R126–129), \(p_3=\operatorname{tr}A^3\), \(Y=A(X,X)\), and
\[
 W_{ijk}=A_{ij}V_k+A_{ik}V_j+A_{jk}V_i,\quad
 S=\operatorname{tf}(\nabla A-W/3),\qquad \Gamma=\nabla A-W.
\]
Here \((\nabla A)_{ijk}=\nabla_k A_{ij}\) is fully symmetric and \(\operatorname{tf}\) denotes the orthogonal projection of a fully symmetric three-tensor onto its tangent tracefree part. There is an exact scalar identity
\[
 3b E(p_3-q/u)=3 E|S|^2+
 E\left[2(q|V|^2-|AV|^2)
       +\frac{|((2u+b)I-2A)V|^2}{d+2}\right].                        \tag{130.1}
\]
Indeed \(C=A/u\) satisfies
\[
  (D_\gamma+2V\cdot\nabla) C=(b/u) C(I-uA)
\]
by \(D_\gamma A=(1-q)A-bA^2,\ D_\gamma u=(1-q)u-b\). Pairing with C under \(u^2dE\) gives
\[
 b E(p_3-q/u)=E|\nabla A-A\otimes V|^2 .
\]
The nonsymmetric component of \(A\otimes V\) is \(A\otimes V-W/3\), of norm squared \(2(q|V|^2-|AV|^2)/3\). The trace of \(\nabla A-W/3\) is \(((2u+b)I-2A)V/3\) by \(\nabla H=uV\). For tangent dimension d the symmetric trace component has squared norm \(3|\operatorname{tr}|^2/(d+2)\). This proves (130.1). In particular every curvature direction i contributes at least
\[
 \left(\frac{2(H-\kappa_i)^2}{d-1}+
             \frac{[2(H-\kappa_i)+3b]^2}{d+2}\right)
        \kappa_i^2 X_i^2/u^2
\]
to the integrand on the right, when \(d\ge2\).

**Affine version.** For a convex body with \(A>0\), use its two-homogeneous function \(\phi(x)=\|x\|_K^2/2\) where \(\|\cdot\|_K\) denotes the Minkowski gauge. Then \(\Gamma/u\) is the tangential restriction of the Cartesian third derivative of \(\phi\). Indeed \(\nabla_{\mathbb R^n}\phi=\nu/u\) along the boundary, \(D^2\phi|_{T\times T}=A/u\), \(D^2\phi(\nu,\cdot)|_T=-V/u\); differentiation in tangent directions gives the stated tensor. Homogeneity annihilates any radial slot of \(D^3\phi\), so \(\Gamma=0\) identically forces \(\phi\) quadratic. In a principal frame,
\[
 E\left[u^2\sum_{ijk}\frac{\Gamma_{ijk}^2}{\kappa_i\kappa_j}\right]
       =E\sum_i (b-2\kappa_i)(u-3\kappa_i) X_i^2 .                    \tag{130.2}
\]
To prove this, pair the C equation with \(C^{-1}\) in \(u^2dE\). Then
\[
 E u^2 \sum_{ijk}
    \frac{(\nabla_k A_{ij}-A_{ij} V_k)^2}{\kappa_i\kappa_j}
       =b E[u(d-uH)]=b E[uG-Y]
\]
using \(\operatorname{div}_\gamma X=d-uH-G\). Expand the numerator as the square of \(\Gamma_{ijk}+A_{ik}V_j+A_{jk}V_i\). At each point the weighted cross terms sum to \(4\sum_j (b-2\kappa_j)V_j^2/\kappa_j\) by \(\sum_i\Gamma_{iij}=(b-2\kappa_j)V_j\). The added tensor has weighted square \(2H\sum_j V_j^2/\kappa_j+2|V|^2\), yielding (130.2).

By symmetry of \(\Gamma\), Cauchy applied separately to each set \(\{\Gamma_{iik}:1\le i\le d\}\) implies
\[
 E\sum_k\frac{\kappa_k(b-2\kappa_k)^2 X_k^2}
                {\kappa_k+\sum_{i\ne k}\kappa_i^2/(2\kappa_i+\kappa_k)}
     \ \le\ E\sum_i (b-2\kappa_i)(u-3\kappa_i) X_i^2 .               \tag{130.3}
\]
For \(i\ne k\) the coefficient of \(\Gamma_{iik}^2\) in (130.2), before the factor \(u^2\), is \(\kappa_i^{-2}+2/(\kappa_i\kappa_k)\), and for \(i=k\) it is \(\kappa_k^{-2}\), proving the asserted denominator. In particular (130.2) is strictly positive on every nonround stationary compact positively curved core in dimension \(n\ge2\). Otherwise the body is an ellipsoid, and writing \(D^2\phi=B\) gives \(b/u=1-\operatorname{tr} B+\nu^\top B\nu,\ 1/u=(\nu^\top B^{-1}\nu)^{-1/2}\). On a two-eigenvalue circle the first quantity on the right is affine in the squared coordinate while the second is strictly convex if the eigenvalues differ; this is impossible for \(b\ne0\), and for \(b=0\) the affine relation itself forces equality.

These do not yet exclude low-curvature directions carrying most of the motion X in the moderate-pressure regime.


**Rigidity consequence.** If \((b-2\kappa_i)(u-3\kappa_i)\le0\) in all principal directions carrying a component of \(X\), the right side of (130.2) is nonpositive and the body is the sphere. For example the condition holds if \(b/2\le\kappa_i\le u/3\) in those directions. No such pinching has been established for all contacts.

**Independent internal check.** The coordinator verified the Gaussian integrations and square decompositions in (130.1)–(130.3), the tangential third derivative of the squared Minkowski gauge, and the stationary ellipsoid rigidity. No new phase or ambient profile is implied.

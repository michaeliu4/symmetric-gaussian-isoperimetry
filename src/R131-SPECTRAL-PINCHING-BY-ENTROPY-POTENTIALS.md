## R131. Spectral pinching by two entropy potentials

Here \(d\ge3,\ b>0,\ A>0\) on a smooth closed connected stationary core, and stability is **not** required. Let
\[
 R=A/H,\quad \lambda_i=\kappa_i/H,\quad Q=\sum_i\lambda_i^2,\quad
 z=Q-1/d,\quad M_*=d\log H-t/2,\quad
 D_* = D_\gamma+2(\nabla\log H)\cdot\nabla .
\]
The convention for Q in this section is not the stability form. We give pointwise restrictions on a nonround example. These are sufficient conditions for roundness, not a proof that minimizers obey them.

First, every nonround core has a nonumbilic point at which
\[
 \frac{2u}{b}<
 \frac{Q\operatorname{tr}(R^{-1})-d}{dQ-1}
 = d\left(1+Q\frac{\sum(\lambda_i-1/d)^2/\lambda_i}{z}\right).
                                                                    \tag{131.1}
\]
This is an all-rank inverse-curvature analogue of a pinching test, with a strict gradient term. A sharper criterion on specified spectral windows is given below.

Indeed \(D_*R=bH(QR-R^2)\) by the Simons identity, since \(D_\gamma H=(1-q)H-bq\), and direct differentiation gives
\[
 D_*M_*=\sum_i(1-2\lambda_i+d\lambda_i^2)X_i^2-duH z.
\]
Apply \(D_*\) to \(\operatorname{tr}R^{-1}/2-M_*\). The part free of first derivatives of R and of \(X_i^2\) is precisely
\[
 H\big[du z-(b/2)(Q\operatorname{tr}(R^{-1})-d)\big].
\]
The positive gradient term from the inverse trace is
\[
 \mathcal C=\sum_{ijk}
  \frac{\lambda_i+\lambda_j}{2\lambda_i^2\lambda_j^2}
  (\nabla_k R_{ij})^2.
\]
This follows by differentiating inverse matrices without choosing derivatives of eigenvectors. We claim that
\[
                \mathcal C>\sum_k(1-2\lambda_k+d\lambda_k^2)X_k^2
                \quad\text{wherever }X\ne0.                         \tag{131.2}
\]

For fixed k put \(x=\lambda_k,\ y_i=\lambda_i/x\ (i\ne k),\ w=\sum_{i\ne k} y_i=1/x-1\). Drop the nonnegative terms having all three indices distinct. For \(X_k\ne0\) set \(p_i=(\nabla_k A_{ii})/(H X_k)\), so \(\sum_i p_i=x\). Fully symmetric Codazzi gives the following contribution to \(\mathcal C/X_k^2\) from the \((i,i,k)\) triples and their permutations:
\[
 \sum_i\frac{(p_i-\lambda_i x)^2}{\lambda_i^3}
        +\sum_{i\ne k}\frac{\lambda_i+x}{\lambda_i^2 x^2}p_i^2 .
\]
For zero \(X_k\) use only nonnegativity. For the other k, complete squares under the trace constraint. With \(P_i=1+y_i+y_i^2,\ g_i=(1+y_i)/P_i,\ S=\sum_{i\ne k}y_i^2g_i,\ T=\sum_{i\ne k}y_i^3/P_i\), the minimum is
\[
 C_k=x\left(\sum_{i\ne k}g_i+\frac{S^2}{1+T}\right).
\]
In detail the unconstrained minimizers are \(p_k=x^2,\ p_i=\lambda_i x/P_i\) for \(i\ne k\); the trace shortage is \(x^2 S\), and the sum of reciprocal quadratic coefficients is \(x^3(1+T)\).

Write \(a=\sum_{i\ne k} y_i/P_i,\ D=\sum_{i\ne k}y_i^2/P_i\), so \(T=w-a-D,\ S=w-a\). The exact excess divided by x is
\[
 \frac{C_k-(1-2x+dx^2)}x=d-1-a+\frac{(D-1)^2}{1+T}-\frac d{1+w}.
\]
Since \(a\le(d-1)/3\), this is strictly positive for \(w>(d+2)/(2(d-1))\). Also \((D-1)^2/(1+T)\ge1-2D-T\), so it is bounded below by \(dw/(1+w)-w-D\ge w[d/(1+w)-4/3]\). This is strictly positive for \(0<w<3d/4-1\). The ranges cover all w when \(d>3\); when \(d=3\) the common endpoint \(w=5/4\) has \(a<(d-1)/3\), because not all \(y_i=1\). This proves (131.2). Integrating against \(H^2 dE\), which makes \(D_*\) symmetric, proves (131.1) since \(X\not\equiv0\) on a nonround core. The final identity in (131.1) follows from expanding \(\operatorname{tr}R^{-1}-d^2=d^2\sum(\lambda_i-1/d)^2/\lambda_i\).

**Window version.** The same proof with \(\beta\operatorname{tr}R^{-1}-M_*\), \(\beta>0\) constant, requires only
\[
 2\beta C_k\ge 1-2\lambda_k+d\lambda_k^2\quad\text{for all k},\qquad
 u/b\ge\beta\,\frac{Q\operatorname{tr}R^{-1}-d}{dQ-1}\quad(z>0).
                                                                    \tag{131.3}
\]
A strict inequality in the second test on any open nonumbilic piece or in the first on any moving direction forces roundness (equivalently for the first, the product of the slack and \(X_k^2\) is positive on a positive-measure piece). A convenient cruder bound is \(C_k\ge1+2(d-4)\lambda_k/3\), by dropping the square in the excess. Thus if all \(\lambda_i\) belong to a fixed interval, the first test for this cruder bound only needs checking at the two endpoints by concavity of its slack. Using the exact bound at equal eigenvalues gives \(C_k=2(d-1)/(d+2)\), so \(\beta=(d+2)/(4d)\) and \(u/b=(d+2)/2\) are exactly the equal-curvature critical constants.

**Logarithmic alternative.** For \(\alpha>0\) constant,
\[
 D_\gamma(-\alpha\log\det R-M_*)
 =d H z(u-\alpha b)
 +\alpha\sum_{ijk}\frac{(\nabla_k A_{ij})^2}{\kappa_i\kappa_j}
 -\sum_i[1+(\alpha-1)d\lambda_i^2] X_i^2 .
\]
Indeed \(D_\gamma\log\det A=d(1-q)-bH-\sum|\nabla A_{ij}|^2/(\kappa_i\kappa_j)\) and \(D_\gamma\log H=1-uq/H-|\nabla\log H|^2\). The middle sum without \(\alpha\) dominates
\[
 \sum_k
 \frac{\lambda_k^2}{\lambda_k^2+
               \sum_{i\ne k}\lambda_k\lambda_i^2/(\lambda_k+2\lambda_i)}X_k^2
\]
by weighted Cauchy on the same Codazzi triples using \(\sum_i\nabla_k A_{ii}=\kappa_k X_k\). Thus roundness also follows if \(\alpha\le\min u/b\) and this last coefficient times \(\alpha\) strictly exceeds \(1+(\alpha-1)d\lambda_k^2\) for every k everywhere. At equal eigenvalues this is exactly \(\alpha>(d+2)/2\), unlike the universal unrefined (131.1). For very low \(\lambda_k\) its directional bound degenerates, while the inverse test (131.1) retains a positive directional sign but pays a potentially large scalar anisotropy term.

**Independent internal check:** the coordinator verified the weighted drift, exact Codazzi minimization and trace shortage, both overlapping spectral sign windows (including the dimension-three endpoint), and the logarithmic critical coefficient. These conditions are sufficient for roundness; there is no claim that all convex contacts satisfy them.

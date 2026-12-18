# B027. A product odd-stability curvature moment

Assume the compact convex stationary setting \(H=u-b\) with normalized Gaussian surface mean \(E\), and the product odd stability used in T67. Write \(q=|A|^2\), \(d=\dim \Sigma\), \(X=x^\top\), \(u=x\cdot\nu\), \(U=Eu\), and \(Q_1(g)=E(|\nabla g|^2-qg^2)\) for odd \(g\). Then
\[
 d(1-Eq)\ \ge\
 b(U-b)+2 E\!\left[|\nabla A|^2+\sum_{i<j}
        \kappa_i\kappa_j(\kappa_i-\kappa_j)^2\right]+E|\nabla u|^2.
\]
Here \(\kappa_i\ge0\) are the principal curvatures. This is a necessary bound with one free-direction stability, not an exclusion of general compact cores.

Indeed \(D x=-x+b\nu\) implies \(Q_1(x)=d-E[q|x|^2]\), summing over components. Since \(D\nu=-q\nu\), \(Q_1(u\nu)=E|\nabla u|^2\). The cross term is
\[
 Q_1(x,u\nu)=E u[(1-q)u-b]=E uDu=-E|\nabla u|^2.
\]
The admissible odd vector field \(x+u\nu\) gives \(E[q|x|^2]+E|\nabla u|^2\le d\).

To rewrite its first term, integrate \(\operatorname{div}_{\Sigma,\gamma}(qX)\) and use \(Du=(1-q)u-b\). Then
\[
 E[q(|x|^2-d)]=bE uq+E X\cdot\nabla q
        =b(U-b)+2E(u\operatorname{tr}A^3-q).
\]
The second equality follows from \(\nabla^2u=\nabla_X A+A-uA^2\) and \(\operatorname{div}_{\Sigma,\gamma}A=0\), so the weighted integral of \(\langle A,\nabla^2u\rangle\) vanishes. Finally the integrated Simons identity \(E q^2=Eq-bE\operatorname{tr}A^3+E|\nabla A|^2\) and \(u=H+b\) yield the claim. The nonnegative spectral difference is exactly \(H\operatorname{tr}A^3-q^2\). This derivation combines the vector test with Transport's integration by parts.

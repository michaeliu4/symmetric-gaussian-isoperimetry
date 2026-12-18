# R114. A radial tensor state detects angular cap–torus seams

The coordinator rechecked the common-measure variation, spherical divergence, and matrix spectral lower bound. See [R113](R113-SCALAR-RADIAL-ANGULAR-RELAXATION-OBSTRUCTION-IN-R4.md) for the scalar negative control.


## R114. Tensor-state radial reduction and a quantitative cap–torus seam

Use spherical probability \(\sigma\), not area. For almost every r set \(E_r=\{\theta:r\theta\in E\}\),
\[
 B=\int_{E_r}\theta\theta^\top\,d\sigma,\qquad v=\operatorname{tr} B,\qquad
 C=B-vI/4,\quad W=B-vI/2,\qquad j=P_\sigma(E_r).
\]
The following applies to finite Gaussian perimeter E, without smoothness; symmetry is only needed to invoke the antipodal profile. On \(0<r<\infty\), let \(\Pi\) denote the radial push of its Gaussian perimeter measure divided by \(\rho(r)\). Thus \(P(E)=\int\rho\,d\Pi\). The functions B, v, W are locally BV, and with \(\|\cdot\|_*\) the nuclear norm, \(\|\cdot\|_{\rm op}\) the operator norm,
\[
 \begin{aligned}
 d\Pi&\ \ge\ \sqrt{\|DB\|_*^2+(j\,dr/r)^2},\\
 d\Pi&\ \ge\ \|DB\pm 4C\,dr/r\|_*,\\
 \|DB\|_*&\ \ge\ \max(|Dv|,\,2\|DW\|_{\rm op}).
 \end{aligned}                                                    \tag{114.1}
\]
These are measure inequalities in the sense of densities against any common positive dominating measure, e.g. the sum of the displayed scalar variations and dr. In particular the maximum is taken **pointwise on densities**, not on total charges of a Borel set.

Indeed, on the reduced boundary write the outer normal \(N=\eta\theta+Y\), \(Y\perp\theta\). The polar-coordinate BV formula is obtained by testing the Euclidean divergence theorem on annuli with the Jacobian removed: radial fields \(r^{-3}\phi(r,\theta)\theta\) leave the derivative in r, spherical tangent fields \(r^{-3}\psi(r,\theta)\) leave \(\operatorname{div}_S\psi/r\), dividing all terms by the unit sphere area. Thus pushing \(\eta\theta\theta^\top\) with the normalized boundary weight gives \(-DB\), and pushing \(|Y|\) gives \(j\,dr/r\) by slicing. Disintegrate this weighted boundary over r with base \(\Pi\). The nuclear norm of the first conditional moment is bounded by the conditional mean of \(|\eta|\); together with the mean of \(|Y|\) the Euclidean length is at most 1. This proves the first bound. For any constant matrix L,
\(\operatorname{div}_S[(I-\theta\theta^\top)L\theta]=\operatorname{tr}L-4\theta^\top L\theta\).
Therefore the push of \(Y\theta^\top\) is \(-4 C\,dr/r\). Adding or subtracting it from the first moment gives the second inequality since \(\|(\eta\theta\pm Y)\theta^\top\|_*=1\). The last bound follows from \(|\operatorname{tr}H|\le\|H\|_*\) and \(\|2H-\operatorname{tr}(H)I\|_{\rm op}\le\|H\|_*\) for symmetric H.

Consequences include \(j\ge4\|C\|_*\) and the following monotonicity test: equality \(\|DB\|_*=|Dv|\) requires a semidefinite derivative with the mass sign at almost every point of its variation measure. The tensor cannot be rotated arbitrarily at constant v without cost.

For a solid Clifford torus of mass v, after any rotation C has spectrum \((q,q,-q,-q)\), \(q=v(1-v)/4\), by the uniform squared coordinate-pair fraction. For an antipodal cap pair of equal mass, the spectrum is \((a,-a/3,-a/3,-a/3)\) with \(a=\sin^3\theta\cos\theta/\pi\): integrate the squared pole coordinate to obtain \(B_{11}=(\theta-\sin(4\theta)/4)/(2\pi)\). A complement has the opposite spectrum. The difference of two such centered tensors has operator norm at least q by the second or third ordered eigenvalue. More sharply, their nuclear distance is at least
\[
              |a-q|+|q+a/3|+2|q-a/3|\ \ge\ 8q/3 .
\]
To see the ordered eigenvalue bound without a matrix perturbation citation, interpolate the two matrices linearly; the ordered eigenvalues are Lipschitz by min–max, and at differentiability points their derivatives are the diagonal entries of the constant velocity in an adapted orthonormal eigenbasis (diagonalize the compressed velocity in repeated eigenspaces). The sum of their absolute values is bounded by the nuclear norm; integrate. Negating both matrices takes care of the complement. The scalar minimum occurs at \(a=q\).

Thus the spherical symmetric difference of these two slices is at least \(2v(1-v)/3\) since it dominates \(\|\Delta B\|_*\). At a radial jump between two such traces, the extra seam charge is at least \(\rho(r)2v(1-v)/3\), even though \(Dv\) does not see the jump. At two different radii with equal occupancy and these slice types, the intervening total radial tensor variation has the same lower bound without \(\rho\), by triangle inequality. This is a quantitative correction to the obstruction in R113. It does not by itself force a loss exceeding the candidate deficit for an arbitrary gradual transition through nonextremal spherical sets.

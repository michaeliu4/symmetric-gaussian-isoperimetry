# S98d. A variable pressure gauge and a strict scalar resolvent bound

Use the notation of S98b, on a smooth compact convex stationary core of rank \(n=d+1\ge3\), with \(H=u-b,\ b>0\). Assume the ordinary stable pressure cap \(b^2\le 4/(d+2)\) (R27); in fact the formulas before strictness only require \(b^2<4d\). Write \(\mathscr D=\Delta_\Sigma-X\cdot\nabla_\Sigma\). No angular symmetry or extra Gaussian line is required for the argument.

For an arbitrary smooth scalar h put
\[
 Y_h=hB + (u-\zeta-nhH/d)(\nu\nu^\top-I/n)
       +\mathrm{sym}\big[\nu\otimes((1-h)X+\nabla h)\big].
\]
Then \(EY_h=(T-\zeta N)^\circ\). Indeed for a constant traceless symmetric K,
\[
 \operatorname{div}_\gamma(\Pi K\nu)=K:A+b\nu^\top K\nu-x^\top K\nu .
\]
Multiply by h and integrate by parts. Equivalently \(Y_h\) is the ambient traceless part of
\(hA+(u-\zeta-hH)\nu\nu^\top+\mathrm{sym}[\nu\otimes((1-h)X+\nabla h)]\).
The constant choice \(h=d(U-\zeta)/(n(U-b))\) recovers S98b. Since
\[
 E|(1-h)X+\nabla h|^2=E[(1-h)^2(d-uH)+|\nabla h|^2]
\]
by \(\operatorname{div}_\gamma X=d-uH-|X|^2\), the orthogonal terms give, with \(\rho=h-1\),
\[
 \begin{split}
 E|Y_h|^2
 &=E q+(b-\zeta)^2-E(u-\zeta)^2/n
       +2E(f\rho)+\tfrac12 E(\rho\,\mathcal L\rho),\\
 f&=q+(\zeta-b)H,\qquad
 \mathcal L=-\mathscr D+d+H^2-bH+2q.
 \end{split}
\]
The potential is bounded below by \(d-b^2/4>0\), so the inverse on the closed smooth core exists (positive coercive form and elliptic regularity). Optimizing gives
\[
 \boxed{\quad a_\zeta\le E q+(b-\zeta)^2-E(u-\zeta)^2/n
                      -2 E(f\,\mathcal L^{-1}f).\quad}                  \tag{98d.1}
\]
One may keep only the constant projection \(E(f\mathcal L^{-1}f)\ge (Ef)^2/E\mathcal L1\), which is at least as good as S98b.1 before its Bessel gains. The pressure-dependent optimal field \(h_\zeta=1-2\mathcal L^{-1}f\) is affine and has derivative \(-2\mathcal L^{-1}H<0\) in the shift for a fixed body. Indeed \(H>0\): convexity and \(\mathscr D H=H-uq\le H\) give the strong minimum principle since \(H\not\equiv0\). The same positivity of the inverse follows from the maximum principle.

For any smooth tangent field W the centered matrix
\[
 Z_W=(\operatorname{div}_\gamma W)(\nu\nu^\top-I/n)
           +2\mathrm{sym}[\nu\otimes AW]
\]
satisfies
\[
 E\,Y_h: Z_W=E\,W\cdot [AX/n+(H I+A)\nabla h].
\]
This follows by integrating the normal term once and using \(\nabla u=AX\). Its squared norm averages to \((d/n)E(\operatorname{div}_\gamma W)^2+2E|AW|^2\). Thus the corresponding squared pairing divided by this norm can be subtracted for every h, including \(h=h_\zeta\), whenever the denominator is positive.

## Rigidity of (98d.1) for all shifts \(\zeta\ge0\)

The round centered sphere has equality because a constant h makes \(Y_h=0\). Suppose there is equality on another body. Put \(h=h_\zeta\), so \(Y_h=K\) constant and traceless by the zero variance. From
\(\mathcal L(h-1)=2[(b-\zeta)H-q]\le db^2/2\) (use \(q\ge H^2/d\)), the maximum principle and the pressure cap imply
\[
 h-1\le \frac{db^2}{2(d-b^2/4)}\le\frac{2d}{d(d+2)-1}<\frac2n .
\]
The preceding \(Z_W\) formula implies \((H I+A)\nabla h=-AX/n\). Let \(v=\Pi K\nu\); then
\[
 \Pi K\Pi=hA-(u-\zeta)\Pi/n,\qquad
 2v=(1-h)X+\nabla h .
\]
At any point, take an orthonormal principal frame, with \(u_i=\kappa_i X_i\). The covariant derivative of the tangential restriction \((\Pi K\Pi)_{jk}\) in the i direction is \(-A_{ij}v_k-A_{ik}v_j\). Antisymmetrize in i,j, put \(k=j\ne i\), and use Codazzi:
\[
 \kappa_j(h_i-v_i)=u_i/n,\qquad
 h_i=-u_i/[n(H+\kappa_i)] .
\]
If \(u_i\ne0\), every \(\kappa_j,\ j\ne i\) is positive and
\[
 h=1+\frac{\kappa_i}{n(H+\kappa_i)}
             +\frac{2\kappa_i}{n\kappa_j}.
\]
Hence \(\kappa_i\) is strictly smaller than all remaining curvatures, with ratio bounded by a uniform constant below 1; all the remaining curvatures coincide. In particular only one \(u_i\ne0\), and the other \(n-2\) directions have \(v_j=0\), giving a common eigenspace of K tangent at that point.

If \(K=0\), the tangential equation and \(h>1\) at any regular point of u preclude unequal curvatures there. Hence u is constant and the body round. Otherwise choose a Gauss normal \(\nu\) with nonzero projection on every distinct eigenspace of K, also a regular value of the Gauss map. Such choices are dense by Sard, and have preimages by compact convexity. Then \(A>0,\ v\ne0\), so the equations force \(\nabla u\ne0\). The common \(n-2\) dimensional tangent eigenspace just found must lie in a K-eigenspace of dimension at least \(n-1\) (that eigenspace is not orthogonal to \(\nu\)). Consequently K has just one exceptional eigenline. Choose such regular generic normals approaching that line and take a convergent subsequence of preimages. There \(h\ge1\) by continuity, and the limiting tangent restriction of K is scalar, so A is scalar. Since \(H>0\), this contradicts the uniform ratio gap. Thus every nonround core loses strictly in (98d.1).

This is a direct pressure-gauge estimate and rigidity statement for the price, not a proof of profile rigidity or a new interval exclusion. It does not require T and N to commute or any numerical search.

**Internal review.** The coordinator cold-read the weighted gauge and resolvent identities, the Codazzi sign and ratio gap, and the Gauss-map argument at the exceptional eigenline. No contact exclusion or effective pressure threshold follows.

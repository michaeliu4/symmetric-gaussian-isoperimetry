# G080. Orientation residual, Newton fluxes and exact angular curvature reduction

Geometry's G77 and G78, distinct from the archived G078 harmonic cancellation. G77 strengthens the angular covariance correction inside [T093](T093-BALL-ARC-CONTACTS-RANKS-FIVE-TO-SEVEN-AT-0638.md). G78 gives simultaneous signed Newton tests and Gauss interpolation, and reduces the pointwise curvature extremum to finitely many equal-transverse profiles with one free principal curvature. The coordinator rechecked the determinant signs, Gaussian divergence and multi-affine extremizer argument. Neither section advances the all-rank profile interval by itself.

## G77. Orientation deficit and the exact degree-two angular moment

For T92's ordinary even-stable centrally symmetric compact convex stationary core put \(d=n-1,\ H=u-b,\ q=\operatorname{tr}A^2,\ t=|x|^2,\ X=x-u\nu,\ G=t-u^2,\ S=E[x\nu^\top],\ U=\operatorname{tr}S,\ \theta=x/r,\ r=\sqrt t\). In a frame diagonalizing S put \(s_i=E x_i\nu_i,\ m_i=E\nu_i^2,\ t_i=E x_i^2=1-m_i+b s_i>0,\ C=\operatorname{diag}(s_i/t_i)\). Define \(Y=\nu-Cx\). Then \(E[x\cdot Cx]=U\) and
\[
 R=E|Y|^2=\sum_i (m_i-s_i^2/t_i)
 =\sum_i (m_i-F_b(s_i))(1-F_b(s_i)/t_i)\le 1-\sum_i F_b(s_i),
\]
where \(F_b(z)=(1+bz-\sqrt{(1+bz)^2-4z^2})/2\). This is factorization of the determinant of the two-dimensional second moment; \(F_b(s_i)\le\min(m_i,t_i)\).

The orientation slack R controls a radial variance: for every \(0<\xi<1\),
\[
 E\frac{(u-U)^2}{u^2+G/\xi+4/((1-\xi)(1+H^2/d))}\le R. \tag{77.1}
\]
Indeed \(f=x\cdot Cx-U\) has even mean zero, \(\nabla_\Sigma f=-2Y_T\). Ordinary stability gives **\(E(1+q) f^2\le4 E|Y_T|^2\)** (the factor is 4, not 1/4). Apply Cauchy to \(u-U=uY_\nu+X\cdot Y_T+f\), costing \(|Y_\nu|^2+\xi|Y_T|^2+(1-\xi)(1+H^2/d)f^2/4\). Consequently T92 (92.2), with its quadratic-support coefficient \(C_0>0\), improves by subtracting \(R/C_0\) on the right, using \(s_i\ge0\) there and \(F_{b_1}\le F_b\). This is an integrated correction, not yet a scalar rank exclusion.

A matching angular identity holds for every \(C^1\) radial observable g:
\[
 nE_\sigma[g(r)\theta\theta^\top]-\bar g I=-P D_g,\qquad
 D_g=E\!\left[\frac{rg'(r)}{L}\left(\operatorname{sym}(x\nu^\top)-u\theta\theta^\top\right)\right],\qquad L=r\rho_n(r).
 \tag{77.2}
\]
Contract with a traceless symmetric matrix, integrate by parts using \(-\Delta_\sigma(\theta^\top B\theta)=2n\theta^\top B\theta\), \(\nabla_\sigma r=-r^2\Pi_\theta\nu/u\) and \(d\sigma=Pu\,dE/L\), and use the zero trace. Thus \(D_{F_n}=S-E[u\theta\theta^\top]\), \(D_{F_{n+2}}=S-UI/n\). For any \(\alpha\), \(g_0=F_{n+2}\) and \(0<b<2\),
\[
 \|D_g-\alpha D_{g_0}\|_F^2\le\frac{4}{4-b^2}E\!\left[\frac Gt\left(\frac{rg'}L-\frac{\alpha t}{n}\right)^2\right].
 \tag{77.3}
\]
In fact the contraction above pairs \(Bx\) with \(\nu-u x/t\) of squared length \(G/t\). For every unit direction e, with \(a=E(x\cdot e)^2,\ z=E(x\cdot e)(\nu\cdot e)\), Cauchy and coordinate drift give \(a\le1+bz-z^2/a\le1+b^2a/4\); hence \(E|Bx|^2\le4\|B\|_F^2/(4-b^2)\). No simultaneous diagonalization of S and \(E[xx^\top]\) is needed.

## G78. Full Newton fluxes and an exact reduction of angular curvature

In the compact stationary setting of G77, write \(\sigma_k\) for elementary symmetric functions of the principal curvatures, \(\sigma_0=1\), and \(P_k=\sum_{\ell=0}^k(-A)^\ell\sigma_{k-\ell}\) for the Newton endomorphism. Then for arbitrary signed smooth \(\psi_k(r,u)\), \(0\le k<d\),
\[
 E\left\{\psi_k[(d-k)\sigma_k-(k+1)u\sigma_{k+1}]
  +(\psi_{k,r}/r-\psi_k)\langle P_k X,X\rangle
  +\psi_{k,u}\langle A P_k X,X\rangle\right\}=0. \tag{78.1}
\]
Indeed \(\nabla_\Sigma X=I-uA\), \(\nabla_\Sigma u=AX\), \(\operatorname{tr}P_k=(d-k)\sigma_k\), \(\operatorname{tr}(AP_k)=(k+1)\sigma_{k+1}\). Codazzi and \(\nabla \sigma_k=\operatorname{tr}(P_{k-1}\nabla A)\) give \(\operatorname{div}P_k=0\) by induction on \(P_k=\sigma_k I-AP_{k-1}\). Use \(\operatorname{div}_\gamma(\psi_k P_k X)\). The Newton identities themselves are standard; the point here is their simultaneous use in contact comparison.

There is a matching geometric interpolation field. For any smooth scalar \(\beta(r,u)\), the degree-one map
\[
 N_\beta=(\nu+\beta X)/\sqrt{1+\beta^2 G}
\]
is homotopic to the Gauss map. In particular its **signed** Jacobian satisfies
\[
 E\!\left[\frac{r^n}{L}\left(
 \frac{\det(B+ X\otimes[(\beta_r/r)X+(\beta_u+\beta^2)AX])}{(1+\beta^2G)^{n/2}}
 -\frac{u}{r^n}\right)\right]=0,\qquad B=(1-u\beta)A+\beta I .
 \tag{78.2}
\]
Before normalization the derivative of \(\nu+\beta X\) has tangential block \(B+X\otimes\nabla\beta\), and normal row \(-\beta(AX)^\top\). Adjoining the unnormalized map as last column and taking a Schur complement gives the determinant displayed. After normalization the missing power is n. Compare with the radial Gauss map \(\beta=1/u\), whose Jacobian is \(u/r^n\), and use that \(r^n/L\) cancels the Gaussian weight up to a constant. No injectivity of this interpolation map is asserted. The choice \(\beta=a/(1+au), a\ge0\), gives \((1+a u)\det(A+aI)/(1+2au+a^2t)^{n/2}\) for the first Jacobian; \(a=0\) includes total Gauss curvature.

**Extremal curvature reduction.** Add any linear combination of the integrands in (78.1), (78.2), with either sign, to any test consisting of a function of \(r,u\) plus an affine combination (coefficients depending on \(r,u\)) of \(q,\ A(X,X),\ |AX|^2\). To bound the result from below for all positive semidefinite shape operators at the given \(u,r,H=u-b\), \(d\ge2\), it suffices to consider the following:

* \(X\) is principal of curvature \(\kappa\in[0,H]\) (arbitrary chosen direction if \(X=0\)).
* Among the remaining \(d-1\) principal curvatures, \(j\in\{1,\dots,d-1\}\) are equal to \((H-\kappa)/j\) and the others vanish, allowing \(H=\kappa\).

For fixed spectrum, diagonalize A. Every term is affine in the squared components of X, also the determinant in (78.2) by its rank-one update (the cofactor formula needs no invertibility). Its minimum on the simplex is at a vertex. Fix that direction and \(\kappa\). With \(z_i\) the remaining curvatures and \(\sum z_i=H-\kappa\), all terms can now be written as symmetric multi-affine functions of z, since \(q=H^2-2\sigma_2\), \(\langle P_k X,X\rangle=G\,\sigma_k(z)\) and \(\sigma_k(A)=\sigma_k(z)+\kappa\sigma_{k-1}(z)\). At fixed \(z_i+z_j\) the objective is affine in \(z_i z_j\). A minimum with the fewest positive entries cannot have two unequal positive entries: either it could be improved by moving the product to an endpoint of its interval, or its value would be unchanged on deleting one entry. This proves the reduction. With no new flux or only k=0,1 and nonnegative net coefficient of q the transverse equalizer reduces to just \(j=d-1\).

For example Transport's extension of the weak support identity by \(v(r,u)=v_0(r)+(u-h)v_1(r)\) contributes the signed integrand
\[
 (u q-H)v+uD v_0+\tfrac12(u-h)^2 Dv_1-v_1|AX|^2,
 \quad D v_i=(d-t+bu)v_i'/r+(G/t)(v_i''-v_i'/r).
\]
This integrates to zero by \(Du=H-uq\) and also lies in the stated affine class. A radial \(k=2\) multiplier adds at most a cubic in \(\kappa\) for fixed j. This extension is a geometric reduction, **not yet a new contact exclusion**; coarse design tests over a few pressures are not rigorous and are not used for the range statements.

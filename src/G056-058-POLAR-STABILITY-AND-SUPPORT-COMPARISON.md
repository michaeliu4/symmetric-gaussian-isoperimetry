# G56. Polar translations and a matrix aperture for convex even-stable cores

Use a smooth compact centrally symmetric convex hypersurface in \(\mathbb R^n\), with the origin in its interior, Gaussian stationarity \(H=u-b\) and even volume-preserving stability. Assume \(b\ge0\); no spare Gaussian line, unconditionality or profile contact is needed. Write \(u=x\cdot\nu,\ X=x-u\nu,\ A=D\nu,\ q=|A|^2,\ L=D+1+q\), where \(D\) is the Gaussian drift Laplacian, and let \(E\) denote normalized Gaussian surface average. Use
\[
 U=Eu,\quad V=\operatorname{Var}u,\quad
 S=E\nu\nu^\top,\quad M=E\nu\nu^\top/u,\quad T=E x\nu^\top=EA+bS .
\]
Here \(M,T\) are positive definite: the first by compactness and the second for \(b>0\) immediately; for \(b=0\), \(A\) is positive definite at a farthest point by comparison with a containing ball and its null line cannot be constant on a neighborhood there. For the identity for \(T\), integrate \(\operatorname{div}_\gamma(\nu_j \Pi e_i)\), where \(\Pi\) denotes tangential projection.

## 1. Polar fourth moments

The map \(Y=\nu/u\) lands on the boundary of the polar body and obeys
\[
 D_{u^2} Y=-(1-b/u)Y,\qquad D_{u^2}=D+2\nabla\log u\cdot\nabla.
\]
This follows from \(L\nu=\nu,\ Lu=2u-b\). For a vector \(p\), put \(z=p\cdot Y,\ g=uz^2,\ S_p=p^\top S p,\ M_p=p^\top M p\). We have \(Lg=bz^2+2u|\nabla z|^2\). Integrating the equation for \(z\) against \(u^2 z^3\) gives \(3E u^2 z^2|\nabla z|^2=E u^2(1-b/u)z^4\). Thus
\[
 3EgLg=E(2+b/u)(p\cdot\nu)^4/u^2 .
\]
Applying stability to \(g-uM_p/U\) gives
\[
 E(2+b/u)(p\cdot\nu)^4/u^2
 \le 12 M_p S_p/U-3(2+b/U+2V/U^2)M_p^2 .                 \tag{56.1}
\]
This uses \(E g L u=2S_p-bM_p\) and \(EuLu=2(U^2+V)-bU\). The coercive coefficient \(2+b/u\) is independent of the curvature spikes.

Put \(h=\nu^\top M^{-1}\nu/(nu)\), so \(E h=1\). Averaging (56.1) in a centered Gaussian \(p\) with covariance \(M^{-1}\) gives
\[
 E(2+b/u)h^2\le(1+2/n)\left[4E h u/U-2-b/U-2V/U^2\right].
\]
Indeed \(E_p M_p S_p=(n+2)\operatorname{tr}(SM^{-1})=n(n+2)E h u\). Completing squares yields
\[
 2E\!\left[h-1-(1+2/n)(u-U)/U\right]^2
   + b E[(h-u/U)^2/u]
 \le \frac4n\left[1-\frac{(n+1)b}{2U}+(1+2/n)V/U^2\right].      \tag{56.2}
\]
Thus the polar quadratic \(h\) approximates the normalized support when pressure and variance approach the spherical endpoint. This inequality alone is not a sharper rank cutoff than R27.

## 2. Vector correction by the moment-matching ellipsoid

Let \(\Lambda=\Lambda^\top>0\) solve
\[
 \Lambda M+M\Lambda=2T
\]
(uniqueness follows by diagonalizing \(M\), and positivity from \(\Lambda=2\int_0^\infty e^{-tM}T e^{-tM}\,dt\)). Set
\[
 v=\Lambda\nu/u,\qquad z=v\cdot\nu,\qquad t=\Pi v,\qquad g=\nabla\log u .
\]
Here \(t\) denotes a tangent vector and \(z,g\) are new notation. Then
\[
 \boxed{\quad E\left[\frac b u\left((z-u)^2+\tfrac12|t|^2\right)
                   +|Av-zg|^2\right]\le\tfrac12 E\nabla|v|^2\cdot g .\quad} \tag{56.3}
\]
Observe that \(2(Av-zg)=u\nabla(z/u)\), so the left side also controls the gradient of the ellipsoid-support ratio. For scalar \(\Lambda\) the right side equals \(-E|v|^2 |g|^2\), forcing \(u\) constant by connectedness and therefore a centered sphere. In general the right side can have either sign a priori. Equivalently the right side is \(\frac12 E |v|^2(q-1+b/u+|g|^2)\) by integration by parts.

For the proof write \(Q(f)=-E f L f\), summed over entries for a matrix. The symmetric part of \((x-v)\otimes\nu\) has zero mean by construction, and \(E z=U\). By the scalar trace identity \(Q(F\otimes\nu)=E(|\nabla F|^2-|F|^2)\), one obtains
\[
 Q((x-v)\otimes\nu)=b U+E[(q-1+|g|^2)|v|^2].
\]
Indeed the \(x\)-term is \(-bU\) and the cross contribution is \(2bEz\), while \(v=\Lambda\nu/u\) and \((D+q)\nu=0\) give the last term by integration by parts. The skew part of \(x\otimes\nu\) is in the kernel of \(L\) since \(L(x\otimes\nu)=b\nu\otimes\nu+2A\). To expand the remaining skew energy, use
\[
 L(v\otimes\nu)=(b/u+2|g|^2)v\otimes\nu
 -2(\Lambda A g/u)\otimes\nu-2v\otimes Ag+2\Lambda A^2/u.
\]
Contracting against \(-\tfrac12(v\otimes\nu-\nu\otimes v)\) gives
\[
 Q(\operatorname{skew}(v\otimes\nu))
  =E[-(b/(2u)+|g|^2)|t|^2+|Av|^2+(A\Lambda v/u-2zAv)\cdot g].
\]
Subtract this from the full energy, then integrate
\(q-1+|g|^2=-b/u-D\log u\),
using \(\tfrac12\nabla|v|^2=A\Lambda v/u-|v|^2g\). This gives precisely the right side minus the left side of (56.3); stability gives nonnegativity.

## G57. Inverse polarity trace and the exact anisotropic obstruction

Continue G56's notation. No commutation is needed. For any smooth even scalar \(p\) put \(M_p=E p\nu\nu^\top\) (now a matrix), \(R_p=M_p T^{-1}\), \(F=p\nu-R_p x\). Then \(E F\otimes\nu=0\), so that
\[
 0\le Q(F\otimes\nu)=
 b\big[\operatorname{tr}(M_p T^{-1}M_p)-E(p^2/u)\big]
  + E\big[|\nabla p+p g|^2-2p^2 |g|^2\big],
 \qquad g=\nabla\log u.
\]
Indeed \((D+1)x=b\nu,\ D\nu=-q\nu\) give the first trace plus \(E[(q-1)p^2+|\nabla p|^2]\). Use \(D\log u=1-q-b/u-|g|^2\) again. In particular \(p=1/u\) cancels the positive square. Writing \(Z=MT^{-1}\), we have the necessary condition
\[
 2E |AX|^2/u^4\le b\left[\operatorname{tr}(MT^{-1}M)-E u^{-3}\right].       \tag{57.1}
\]
This rules out every nonround example with \(\operatorname{tr}(MT^{-1}M)\le E u^{-3}\): \(u\) must be constant, and then maximum and minimum of \(|x|\) coincide. It also immediately treats \(b=0\) in this scope.

A clarifying exact form (coordinator, using the Rank moment relation) is
\[
 2E |AX|^2/u^4+b E u|Z\nu-u^{-2}\nu|^2
 \le -2E (Z^\top Z\nu)\cdot AX = E |Z\nu|^2 (d-|x|^2+bu).          \tag{57.2}
\]
Here \(d=n-1\). For any constant matrix \(B\),
\[
 2\operatorname{tr}(B M)-\operatorname{tr}(B T B^\top)-E u^{-3}
   = -E u |B\nu-u^{-2}\nu|^2-E X\cdot B^\top B\nu .
\]
The left side is maximized at \(B=Z\). To see \(b\,E X\otimes\nu=2E AX\otimes\nu\) directly, note that
\((D+q)(u x)=(2A-bI)X\); test against \(\nu\) and use \((D+q)\nu=0\). Finally integrate \(\operatorname{div}_\gamma(|Z\nu|^2 X)\). This proves (57.2). In particular nonroundness requires positive covariance of \(|Z\nu|^2\) and \(d-|x|^2+bu\). No argument here proves that this covariance must be too small. An equivalent version, for any constant \(s>0\), is
\[
 2s^4 E |AX|^2/u^4+b E (s^2-u^2)^2/u^3
     \le b\,\operatorname{tr}[(s^2 M-T)T^{-1}(s^2 M-T)] ,
\]
which isolates the necessary deviation of the polar moments from proportionality.

A matrix enhancement follows by taking each component of \(F\) separately and polarizing:
\[
 b\big[MT^{-1}M-E(\nu\nu^\top/u^3)\big]
 +2 E\left[\frac{\operatorname{sym}(\nu\otimes Ag)-|g|^2\nu\nu^\top}{u^2}\right]\succeq0.
\]
This follows from integrating \(-D\log u\) against the matrix \(\nu\nu^\top/u^2\). Its trace is exactly (57.1).

## G58. A convex ambient support equation and rotation shear

Assume here \(A>0\) everywhere. No stability is needed until invoking the final comparison. Write \(h\) for the one-homogeneous Euclidean support of the convex body, evaluated at its unit normal \(\nu\). Thus \(h(\nu)=u,\ \nabla_{\rm amb}h=x\). Write \(d=n-1,\ \Pi=I-\nu\otimes\nu,\ \sigma=|X|^2\). At \(\nu\),
\[
 B=\nabla^2_{\rm amb}(h^2/2)=uA^{-1}+x\otimes x,\qquad Q=B^{-1},
 \qquad \Pi Q\Pi=A/u,\quad Qx=\nu/u ,
\]
where the tangent inverse is extended by zero. The stationary equation is
\[
 \mathcal F_\nu(B)=1,\qquad
 \mathcal F_\nu(C)=\operatorname{tr}(\Pi C^{-1})+b(\nu^\top C\nu)^{-1/2}.
\]
This is convex on positive definite matrices, and strictly convex for \(b>0\). Indeed in any symmetric direction \(D_0\) the second derivative is
\[
 2\operatorname{tr}(\Pi C^{-1}D_0 C^{-1}D_0 C^{-1})
 +\frac{3b}{4}(\nu^\top C\nu)^{-5/2}(\nu^\top D_0\nu)^2 .
\]
If the first term vanishes then \(D_0 C^{-1}\Pi=0\), so \(D_0\) is a multiple of \(C\nu\otimes C\nu\), and the second term is strict unless this multiple is zero. For every two-homogeneous smooth perturbation \(\psi\),
\[
 \operatorname{tr}\left[(Q\Pi Q+b\,\nu\otimes\nu/(2u^3))
                      \nabla^2_{\rm amb}\psi\right]
       = L(\psi/u)/u .                                           \tag{58.1}
\]
In fact differentiating \(h^2/2\) at speed \(\psi\) gives normal speed \(\psi/u\). The residual \(\mathcal F_\nu-1=(H-u+b)/u\) vanishes identically, hence its first variation is \(-L(\psi/u)/u\); alternatively this follows by direct coordinate differentiation. The matrix multiplying the ambient Hessian in (58.1) is positive definite for \(b>0\), since the first summand has kernel spanned by \(x\), and \(x\cdot\nu=u>0\).

If a second positively curved centered convex body with support \(h_*\) satisfies \(H_* -h_*+b\le0\) in its own normal coordinates, set \(C=\nabla^2_{\rm amb}(h_*^2/2),\ \eta=h_*^2/u^2\). Pointwise,
\[
 \frac1u L\left(\frac{h_*^2-u^2}{2u}\right)
  =1-\mathcal F_\nu(C)
   +\operatorname{tr}\!\left[\Pi Q(C-B) C^{-1}(C-B)Q\right]
   +\frac b u\left(\eta^{-1/2}-1+\frac{\eta-1}{2}\right)\ge0 .   \tag{58.2}
\]
This is the exact convexity remainder by the inverse identity. Integrating after multiplication by \(u^2\) gives
\(E(2-b/u)(h_*^2-u^2)\ge0\), strictly when \(b>0\) unless the supports agree. In particular for an ellipsoid \(C\) is constant, with eigenvalues \(a_i^{-2}\); the hypothesis holds precisely if
\[
 \sum_i a_i^2+\max_i a_i(b-a_i)\le1 .
\]
To see this, \(\mathcal F_\nu(C)\) is convex in the simplex coordinates \(\nu_i^2\) so its maximum occurs at an axis. Consequently
\[
 \operatorname{tr}[(2S-bM)C]\ge 2Eu^2-bU .
\]
This bounds the orientation dependence of \(2S-bM\) simultaneously against all such ellipsoids.

For each skew generator \(\Omega\) let \(h_\tau(\nu)=h(e^{-\tau\Omega}\nu)\), \(B_\tau=\nabla^2_{\rm amb}(h_\tau^2/2)\) at the fixed unit normal, and \(C_\Omega=\dot B_0\). Applying (58.1) twice to this family of solutions, then summing over the elementary unit coordinate rotations, gives the exact identity
\[
 L\left(\operatorname{tr} A^{-1}-d u+\sigma/u\right)
   =2u\sum_\Omega \operatorname{tr}(\Pi Q C_\Omega Q C_\Omega Q)
        +3b \sigma/u^2 .                                       \tag{58.3}
\]
Indeed the sum of the second angular derivatives of \(h_\tau^2/2\) is the spherical Laplacian, and \(\sum_\Omega|\partial_\tau h_\tau|^2=\sigma\). All terms in the displayed sum are nonnegative. At a fixed point keep just the rotations fixing \(\nu\) (one can take an adapted orthonormal frame). Then \(Q C_\Omega Q=-[\Omega,Q]\), and \(B=u A^{-1}+xx^\top\). The tangent contribution of each such square, after multiplying by \(u\), is
\(\operatorname{tr}([\Omega,A]A^{-1}[\Omega,A])+|A\Omega X|^2/u\).
Summing in a principal frame yields the lower bound
\[
 L\left(\operatorname{tr} A^{-1}-d u+\sigma/u\right)
 \ge 2(q\operatorname{tr}A^{-1}-dH)
       +\frac2u(q\sigma-|AX|^2)+3b \sigma/u^2 .                 \tag{58.4}
\]
In the first term use
\(\sum_{i<j}(k_i-k_j)^2(1/k_i+1/k_j)=q\operatorname{tr} A^{-1}-dH\).
The remaining rotations in (58.3), sending \(\nu\) to principal directions, were not estimated here.

For a comparison in (58.2), if \(w=(h_*^2-u^2)/(2u)\), every connected pair of antipodal components of its positive set carries a nonnegative test with positive \(E f L f\) when \(b>0\). Namely take its restriction there extended by zero, and integrate by parts. Such restrictions lie in \(H^1\) by smoothness and truncation on components of \(\{w>\varepsilon\}\) followed by the limit. Hence even volume-preserving stability permits at most one antipodal orbit of positive components. The same conclusion applies to the left bracket of (58.3) on regions where its right side is strictly positive somewhere. This is a nodal restriction, not a classification of the hypersurface.


Internal audit: the exact weighted polarity identities, noncommuting centering matrices, Hessian convexity, and rotation commutator bound were independently reviewed. The projective positive-set restriction extends/reproves an earlier nodal mechanism; triaxial nowhere-principal conclusions are already present in S28. No global symmetry or roundness classification is asserted.

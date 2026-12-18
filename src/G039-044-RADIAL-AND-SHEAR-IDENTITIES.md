# Radial duality, shear and curvature dispersion

The scope changes across sections: the resolvent identity G40 assumes unconditionality, while radial duality, the homogeneous support Hessian identities and the constant-matrix shear do not. The algebra and exact bounds were cold-read within those assumptions. No general replacement for the two-block monotone shear is known.

## G39. Exact radial dual identity in arbitrary dimension, including nonprincipal directions

Use a smooth compact centrally symmetric Gaussian stationary hypersurface with \(u=x\cdot\nu>0,\ H=u-b,\ V=2-b/u>0\), stable for even volume-preserving variations. Let \(E\) denote normalized Gaussian surface integral, \(A=D\nu,\ L=D+1+|A|^2\), where \(D\) is the Gaussian drift Laplacian on the hypersurface of dimension \(d\). Define
\[
 s=|x|^2/2,\quad X=\nabla s=x^\top,\quad \sigma=|X|^2,\quad
 \kappa=A(X,X)/\sigma,\quad c=2/V,\quad F=D s=d-2s+b u,\quad
 F_1=1-u\kappa,\quad D_\perp=F-F_1 .
\]
The quantities involving \(\kappa\) can be set arbitrarily on \(\sigma=0\) when multiplied by \(\sigma\). For any smooth positive function \(\phi(s)\), put \(\chi=u\phi,\ \ell=u\phi'/\phi\). Then
\[
 0\ge E\frac{\chi^2\sigma}{2u-b}
 \left[-b F_1-(1+c)\kappa F-\frac{\sigma}{u}(2\kappa+\ell)^2\right]. \tag{39.1}
\]
Equivalently,
\[
 0\ge E\frac{\chi^2\sigma}{2u-b}
 \left[X\kappa+((2-c)\kappa-b)F_1-c\kappa D_\perp
     -\frac{\sigma}{u}((1+c)\kappa^2+(\kappa+\ell)^2)\right]. \tag{39.2}
\]
After integrating \(F_1\), this becomes
\[
\begin{aligned}
0\ge E\frac{\chi^2\sigma}{2u-b}
 \Big\{ &(1+c)X\kappa+[b-(2+2c)\kappa]D_\perp\\
 &+\frac{\sigma}{u}\big[-\kappa((2c^2+3)\kappa+cb)+2(\kappa+\ell)(b-(2-c)\kappa)-3(\kappa+\ell)^2\big]\Big\}. \tag{39.3}
\end{aligned}
\]
This is precisely the raw identity of S34–37 with \(w^2=\sigma,\ w\kappa'=X\kappa,\ gw=D_\perp,\ Y=\chi\). No assumption that \(X\) is principal is needed; no penalty term involving \(|AX-\kappa X|\) occurs. In the two-block class \(s\) is strictly increasing on the open meridian and allows the adaptive multiplier. In general only a multiplier \(\phi\) common to an entire radial level has been justified here.

**Direct proof.** The ground state transform \(Lu=2u-b\) gives, for any smooth even \(z\),
\[
 E u^2|\nabla z|^2\ge\inf_a E u^2 V(z-a)^2
\]
by centering \(u(z-\mathrm{constant})\) and using stability. Cauchy after weighted integration by parts gives \(E u^2|\nabla z|^2\le E(u^2/V)(D_{u^2}z)^2\), where \(D_{u^2}=D+2\nabla\log u\cdot\nabla\). Use \(z'=\phi\) in \(s\). Since \(Xu=\kappa\sigma,\ XF=(b\kappa-2)\sigma\), the resulting integral is
\[
 0\ge E\frac{\chi^2}{V}\left[V\sigma-\left(F+\frac{\sigma}{u}(2\kappa+\ell)\right)^2\right].
\]
In the \(F^2\) term integrate one \(F\) by parts, using \(X\log(\chi^2/V)=[(3-c)\kappa+2\ell]\sigma/u\). This proves (39.1).

For (39.2), write \(W=\chi^2\sigma/(2u-b)\). Since \(X\sigma=2F_1\sigma\),
\[
 E W Xg=-E W g\left[F+2F_1+\frac{\sigma}{u}((2-c)\kappa+2\ell)\right].
\]
Use \(g=\kappa\) to pass between (39.1) and (39.2); use \(g=(2-c)\kappa-b\), with \(X c=-(c-1)c\kappa\sigma/u\), to eliminate \(3g F_1\) in three times (39.2), obtaining (39.3). The integrations are legitimate even across \(\sigma=0\), since \(Wg\) is smooth, \(g\) bounded and \(X\kappa\) bounded on the nonzero locus from the smoothness and normalization of \(X\); equivalently use cutoffs in \(\sigma\) and \(X\sigma=O(\sigma)\). In (39.1) one may allow zeros or sign changes in \(\phi\) by expanding the square.

**Gap.** The restricted kinematic and shear barriers G7–9 and S38–39 do not yet follow in general from this identity. In particular \(D_\perp\) can have either sign and \(\kappa\) need not be constant on a level of \(s\).

## G40. Resolvent interpolation of the unconditional shear flux

Jointly motivated by Stability's inverse-diagonal shear. Assume a smooth compact strictly positively curved **unconditional** stationary body in an orthonormal coordinate system. Retain G39 notation. Put
\[
 r_i=\nu_i/x_i,\quad J=\operatorname{diag}(r_i),\quad \Pi=I-\nu\nu^\top,
 \quad R=\Pi J\Pi|_{T\Sigma},\quad C=A-R .
\]
These ratios are smooth and strictly positive, including on mirrors: transversality to each coordinate mirror follows from the support \(u>0\), both numerator and denominator are odd under the corresponding reflection and the transverse derivative of the numerator there is the positive normal curvature. Away from mirrors use strict convexity and the reflected boundary points. In particular the following matrices have uniform spectral bounds on a fixed compact body.

For \(a\ge0\) put \(\lambda=a u,\ P=(J+\lambda I)^{-1},\ Z=(R+\lambda I)^{-1},\ T=\nu^\top P\nu\), where \(Z\) acts on tangent space only. We claim
\[
 \operatorname{div}_\gamma(u T C Z X)=
 T\langle(bI-2A)X,ZR X\rangle-u^2\|C Z\|^2
 +\partial_\lambda(\lambda^2 T |C Z X|^2). \tag{40.1}
\]
Here \(\operatorname{div}_\gamma\) is surface divergence with Gaussian drift, \(\|\cdot\|\) the Frobenius norm, and \(\partial_\lambda\) holds the geometry fixed. Conversely the divergence on the left includes the variation of \(\lambda=a u\) along the surface.

**Pair fluxes.** Write \(p_i=(r_i+\lambda)^{-1}\), \(g_{ij}=\nu_i x_j-\nu_j x_i,\ f_{ij}=\nu_i x_j+\nu_j x_i\). The Jacobi equations \(Lg_{ij}=0,\ Lf_{ij}=4A_{ij}+2b\nu_i\nu_j\) imply
\[
 W_{ij}=(g_{ij}\nabla f_{ij}-f_{ij}\nabla g_{ij})/2
   = x_i^2 x_j^2(r_i\nabla r_j-r_j\nabla r_i),\quad
 \operatorname{div}_\gamma W_{ij}=g_{ij}(2A_{ij}+b\nu_i\nu_j).
\]
For the moment hold \(\lambda\) fixed. Let \(L_0=\Pi P\nu,\ G=A\Pi-\Pi J\), so \(G e_i=x_i\nabla r_i\). Then
\[
 L_0=T Z R X/u,\quad \Pi P\Pi|_{T\Sigma}=Z+L_0\otimes L_0/T,
 \qquad G=C\Pi+(RX/u)\otimes\nu^\top
\]
where the last tensor denotes the map \(v\mapsto(RX/u)(\nu\cdot v)\). The first two identities are the block inverse formula using \(\Pi J\nu=-RX/u\), obtained from \(Jx=\nu\).

Put \(V=\sum_{i<j}(p_j-p_i)W_{ij}\), \(U=x\cdot P\nu\); then \(\lambda U+T=u\). Summing first in one index,
\[
 V=G(uP x-Ux)=T C Z X,\qquad
 \sum_{i<j}(p_j-p_i)\operatorname{div}_\gamma W_{ij}
    =b(U-uT)-2AX\cdot L_0=(bX-2AX)\cdot L_0.
\]
For the first formula the vector \(uP x-Ux\) is tangent and its image under \(R+\lambda I\) is \(T X\). For the second, expand the squared differences \((r_i-r_j)^2p_i p_j\), using \(P\nu+\lambda P x=x,\ PJ\nu=\nu-\lambda P\nu\) and \(A\nu=0\).

The derivative of the pair weight contributes
\[
 D_*=\sum_{i<j} W_{ij}\cdot\nabla(p_j-p_i)
   =AX\cdot GP^2\nu-u\|GP\|^2 .
\]
Indeed \(\sum x_i^2\nabla r_i=AX,\ \sum x_i^2 r_i=u\). Write \(Y=C Z X,\ D_0=(A+\lambda I)L_0/T\), so
\[
 GP=CZ\Pi+D_0\otimes(P\nu)^\top,\quad
 uD_0=AX-\lambda Y,\quad
 u CZ L_0=V+\lambda\partial_\lambda V+\lambda |P\nu|^2Y .
\]
Here the last identity uses \(\partial_\lambda T=-|P\nu|^2,\ \partial_\lambda Z=-Z^2\). Substituting into \(D_*\) gives
\[
 \begin{aligned}
 uD_* &=-u^2\|CZ\|^2+(-AX+2\lambda Y)\cdot(V+\lambda\partial_\lambda V)+
                 \lambda^2 |P\nu|^2 |Y|^2\\
       &=-u^2\|CZ\|^2-AX\cdot\partial_\lambda(\lambda V)
              +\partial_\lambda(\lambda^2 T|Y|^2).
 \end{aligned}
\]
When evaluating \(\operatorname{div}_\gamma(u V)\) at variable \(\lambda=a u\), the product and chain rules add \(AX\cdot\partial_\lambda(\lambda V)\) since \(\nabla u=AX\), proving (40.1).

**Consequences.** At \(a=0\) we obtain Stability's flux; at \(a\to\infty\), multiply by \(a^2\) and use \(Z\sim I/\lambda,\ T\sim1/\lambda\). The two endpoint identities, the latter rearranged, are
\[
 \operatorname{div}_\gamma(u^2 C R^{-1}X)=u(b-2\kappa)\sigma-u^2\|C R^{-1}\|^2 ,
\]
\[
 \operatorname{div}_\gamma(u C X)=b\langle X,RX\rangle-2|RX|^2+|CX|^2-u^2\|C\|^2 .
\]
Integration of (40.1) in \(a\) with weight \(a^p,\ 0\le p<1\) and then on the closed surface gives
\[
 E\,u^{-1-p}\!\int_0^\infty\lambda^p T\langle (bI-2A)X,ZR X\rangle\,d\lambda
 =
 E\,u^{-1-p}\!\int_0^\infty\lambda^p
 [u^2\|C Z\|^2+p\lambda T|C Z X|^2]\,d\lambda\ge0 .
\]
Convergence follows from the bounds at infinity just used and uniform boundedness at zero. For \(p=0\) the derivative contribution disappears and \(\int_0^\infty\|CZ\|^2\,d\lambda=\operatorname{tr}(C^2 R^{-1})\); the other integral uses the positive divided difference of the logarithm on the spectra of \(J,R\). In particular
\[
 E\,u^{-1}\left\langle (bI-2A)X,
  R\sum_i \nu_i^2\,\frac{\log R-\log r_i}{R-r_i I}\,X\right\rangle
    =E\,u\,\operatorname{tr}(C^2R^{-1}).
\]
The matrix quotient is evaluated by spectral calculus with continuous diagonal value \(1/r_i\). No positivity or commutation of \(C\) is assumed. The use of coordinate reflections, however, is essential here. The identity alone gives no general geometric replacement for G7–9.

## G41. Exact level optimization and the strict variance gate

Retain G39 with a strictly positively curved compact convex body, \(b>0\). Put
\[
 \Theta=\frac{u^3}{2u-b},\quad m=\frac{2\kappa}{u},\quad
 \bar m(s)=\frac{E[\Theta\sigma^2 m\mid s]}{E[\Theta\sigma^2\mid s]},
 \quad B(s)=\exp\left(-\int_{s_*}^{s}\bar m(t)\,dt\right).
\]
Use the bounded version on the radial interval, arbitrary in \([0,\sup m]\) on levels with zero denominator. The measure of \(s\) weighted by \(\sigma\) or \(\sigma^2\) is absolutely continuous by the coarea formula; if nonround, the latter weighted density is positive at every regular value in the interior of the image. Define
\[
 U=\frac{-b(1-u\kappa)-(1+c)\kappa F}{u}
                       -\sigma (m-\bar m)^2.
\]
Then every smooth real \(g(s)\) satisfies
\[
 E\,B^2\Theta\sigma U\,g^2\le E\,B^2\Theta\sigma^2(g')^2. \tag{41.1}
\]
In particular a nonround body necessarily satisfies the **strict** inequality
\[
 E\,B^2\Theta\sigma\frac{-b(1-u\kappa)-(1+c)\kappa F}{u}
       < E\,B^2\Theta\sigma^2(m-\bar m)^2 .
\]
The variance on the right measures the precise loss from using a single logarithmic derivative on each radial level. It vanishes when \(\kappa/u\) is constant on each level, as for the two-block meridians.

To see (41.1), take \(\phi=B g\) in (39.1), written with the derivative cost \(\Theta\sigma^2(\phi'+m\phi)^2\). This is justified by smooth approximation, with bounded derivatives converging Lebesgue-a.e. in \(s\), and coarea. Conditional averaging kills the cross term. Equality at \(g=1\) would imply \(E B^2\Theta\sigma U\,h(s)=0\) for every smooth \(h\) by varying \(1+\varepsilon h\).

At the largest radius \(r\), each contact has \(\sigma=0,\ u=r,\ A\ge I/r\). In particular \(F=d-r^2+b r\le0\). Equality would make the enclosing sphere stationary at the same pressure and tangent from outside, forcing coincidence by the local strong comparison principle (the nonnegative graph difference solves a linear uniformly elliptic equation locally, with bounded zeroth-order coefficient). Thus \(F<0\) in the nonround case. By compactness and strict positive curvature, the first term of \(U\) is uniformly positive on all sufficiently high regular levels, and \(\sigma\to0\) uniformly there, so \(U>0\) there. A nonnegative \(h\) supported in an interval of such regular levels, chosen by Sard's theorem, contradicts the asserted vanishing. At the smallest radius the reverse strict sign holds. Hence a nonround candidate must pay for this upper-end positivity by negative potential elsewhere; this is not yet excluded.


## G42. A frame-free shear square from homogeneous support derivatives

Unlike G40, no coordinate-symmetry hypothesis is needed. Assume a smooth closed strictly positively curved convex hypersurface satisfying \(H=u-b\), with origin in the interior. No stability, minimality, or extra line is required. Continue G39's notation and write \(k_i\) for principal curvatures in an orthonormal principal frame \(e_i\), \(X_i=x\cdot e_i,\ K=\det A\). Let \(h\) be the one-homogeneous support function on ambient vectors except zero. At the normal \(\nu\),
\[
 h=u,\quad \nabla_{\mathbb R}h=x,\quad
 B=D^2_{\mathbb R}(h^2/2)=uA^{-1}+x\otimes x ,
\]
where the tangent inverse \(A^{-1}\) is extended by zero on \(\nu\). Thus \(B\nu=ux\) and the positive definite comparison matrix \(uB^{-1}\) takes \(x\) to \(\nu\), with tangent compression exactly \(A\). Write \(C_i=\partial_{e_i}B\) for differentiation on the normal sphere in the constant ambient trivialization. The tensor \(C_{ijk}\) is fully symmetric, with all normal slots zero by homogeneity.

**Exact identity.**
\[
 E\sum_i k_i^2\|A^{1/2} C_i A^{1/2}\|^2
   = E\sum_i (b-2k_i)(u-3k_i) X_i^2 .                         \tag{42.1}
\]
In particular the right side is strictly positive for a nonround such hypersurface. Zero would force \(B\) constant, i.e. the support of a centered ellipsoid. At semiaxis tips with semiaxis \(a_i\), the stationary equation would then require \(a_i(1-\sum_j a_j^{-2})+1/a_i=b\). For two distinct axes subtraction gives \(1-\sum_j a_j^{-2}=1/(a_i a_j)\). Alternatively and conclusively, by the trace formula below \(C=0\) forces \((2A-bI)X=0\) everywhere. Along any nonconstant integral curve of \(X\), \(\nu-bx/2\) is therefore constant; its two limits along subsequences at either end occur at distinct radii where \(X=0\), since \(\dot{s}=\sigma\). At both such points \(x=|x|\nu\). The constant vector cannot be zero as the radii differ, so the directions must agree up to sign. A centered ellipsoid has equal radial lengths in opposite directions, a contradiction. This last argument, inherited from G27's equality mechanism, avoids relying on the tip equations alone.

**Calculation and weighted extension.** Write \(P_{ijk}=(\nabla^\Sigma_i A)_{jk}\). The tensor is fully symmetric by Codazzi and \(\sum_j P_{ijj}=k_i X_i\) by stationarity. For a smooth parameter \(a=a(u)\), define the tensor
\[
 C^{[a]}_{ijk}=-\frac{u P_{ijk}}{k_i k_j k_k}
   +a\left(\frac{X_i\delta_{jk}}{k_j}+\frac{X_j\delta_{ik}}{k_i}
             +\frac{X_k\delta_{ij}}{k_i}\right).
\]
At \(a=1\) this is \(C_{ijk}\): a unit derivative in the normal variable differentiates on the hypersurface with velocity \(e_i/k_i\), so differentiate \(uA^{-1}+x\otimes x\) in tangent slots. Taking the trace gives
\[
 \operatorname{tr}(A^2 C^{[a]}_i)=[a(H+2k_i)-u]X_i .              \tag{42.2}
\]
Let \(W(u)>0,\ a=1+u W'/(2W)\). Put \(\mathcal N_a=\sum_{ijk} k_i^2 k_j k_k (C^{[a]}_{ijk})^2\). Then
\[
 E W\mathcal N_a= E W\sum_i X_i^2\Big[
 b u+(2(a-1)^2-2)u k_i-(2a^2+2a-1)b k_i
       +(d(a-1)^2+6a^2)k_i^2\Big].                             \tag{42.3}
\]
Taking \(W=1\) gives (42.1), while \(W=u^{-2}\) gives the log-determinant identity of Stability S5.

For verification put \(S=\sum P_{ijk}^2/(k_j k_k),\ k=A(X,X),\ p=|AX|^2\). Direct expansion gives
\[
 \mathcal N_a=u^2 S-2a u\,AX\cdot \nabla\log K-4a u k
                         +a^2[(d+6)p+2H k].
\]
The standard Simons equation gives \(D\log K=d(1-q)-bH-S\), \(q=|A|^2\). Since \((Wu^2)'=2a Wu\), its weighted integral removes the mixed logarithmic term exactly. Finally \(Du=(1-q)u-b,\ \operatorname{div}_\gamma X=d-Hu-\sigma\) give
\[
 E W u^2(1-q)=E W[b u-(2a-1)p],\qquad
 E W b u(d-Hu)=E W b[u\sigma-(2a-1)k].
\]
Substitution proves (42.3) with no derivative of \(a\).

A simultaneous lower bound follows as in S5 by Cauchy in each disjoint Codazzi block \(ijj\) and its permutations:
\[
 \mathcal N_a\ge\sum_i\frac{k_i^2 X_i^2}{D_i}[a(H+2k_i)-u]^2,\quad
 D_i=k_i^2+\sum_{j\ne i}\frac{k_i k_j^2}{k_i+2k_j}.           \tag{42.4}
\]
In fact \(C^{[a]}_{ijj}\) occurs with weight \(k_i^2 k_j^2+2k_i k_j^3\) for \(j\ne i\), and \(C^{[a]}_{iii}\) with weight \(k_i^4\); use (42.2). These inequalities supply genuine curvature-dispersion corrections but not a general comparison. For example with \(a=1\) the unsigned contribution of directions \(k_i<b/2\) or \(3k_i>u\) may still compensate medium principal curvatures.

## G43. Positive shear coefficient and arbitrary local multipliers

This sharpens the last sentence of G42: after the Codazzi trace correction, **high principal curvatures cannot contribute the compensating sign**. Use \(d\ge2\) and all standing assumptions of G42. Write
\[
 z_i=2k_i-b,\quad
 M_i=u-3k_i+\frac{k_i^2 z_i}{D_i},\quad
 Y_i=3-\frac{k_i(H+2k_i)}{D_i},\quad
 Z_i=d+6+\frac{2H}{k_i}-\frac{(H+2k_i)^2}{D_i}.
\]
Then
\[
 M_i=\frac{1}{D_i}\sum_{j\ne i}
       \frac{k_i k_j\,[k_i^2+(u-k_i)k_j]}{k_i+2k_j}>0,           \tag{43.1}
\]
by \(u=H+b>k_i\) for \(b\ge0\); the sign hypothesis \(b\ge0\) is used for this positivity. Also \(Z_i\ge0\), with equality exactly when the point is umbilic. In fact put \(p_j=k_j/k_i,\ D=D_i/k_i^2=1+\sum_{j\ne i}p_j^2/(1+2p_j)\). Directly
\[
 Y_i=\frac1D\sum_{j\ne i}\frac{p_j(p_j-1)}{1+2p_j},\qquad
 Z_i=\sum_{j\ne i}\frac{(p_j-1)^2}{1+2p_j}-D Y_i^2
    \ \ge\ \frac1D\sum_{j\ne i}\frac{(p_j-1)^2}{1+2p_j}
\]
by Cauchy.

The family of inequalities for **every** smooth real multiplier \(f\) on the hypersurface, not only radial or support-dependent functions, is
\[
 E\sum_i\left[ u^2 Z_i(\nabla_i f)^2
    +2u z_iY_i X_i f\nabla_i f-z_i M_i X_i^2 f^2\right]\ge0.    \tag{43.2}
\]
For \(f=1\) this follows from (42.1) and (42.4). Consequently if \(b\ge0\), every nonround such hypersurface admits some point and principal direction with \(X_i\ne0,\ k_i<b/2\). Otherwise (43.1) forces \((2A-bI)X=0\) everywhere. In that case (42.1) forces \(B\) constant; the strictness argument of G42 finishes. No stability is needed.

**Proof for arbitrary multipliers.** In G42 replace the first term of \(C^{[a]}\) by \(-u f P_{ijk}/(k_i k_j k_k)\), and replace each \(a X_i\) by \(V_i=f X_i+u(\nabla_i f)/k_i\). Denote the new symmetric tensor by \(\widehat C\). Its weighted square expands to
\[
 u^2 f^2 S-2u f\,A V\cdot\nabla\log K-4u f\,V\cdot\nabla u
       +\sum_i[(d+6)k_i^2+2H k_i]V_i^2 .
\]
Because \(\nabla(f^2u^2)=2u f A V\), the integrated Simons equation still cancels the logarithmic term. Integration of \(Du\) and \(\operatorname{div}_\gamma X\) as before leaves
\[
 E\sum_i\big[(bu+d k_i^2+b k_i)f^2 X_i^2
    -2 f X_i V_i k_i(d k_i+b+2u)
    +((d+6)k_i^2+2H k_i)V_i^2\big].
\]
By the trace correction this dominates \(E\sum_i(k_i^2/D_i)[(H+2k_i)V_i-u f X_i]^2\). Subtract and expand, obtaining (43.2). All expressions are independent of the chosen frame in each repeated-eigenvalue subspace. In particular (43.2) supplies a local test with a gradient cost vanishing at every umbilic point; it has not ruled out the compensating low-curvature sector.

## G44. Constant-matrix shear without coordinate mirrors

Use the compact smooth stationary convex setup of G42, but only \(u>0\) is needed algebraically. Let \(Q\) be any constant symmetric ambient matrix with \(s=\nu\cdot Qx>0\) on the surface (in particular a neighborhood of the identity is allowed). Put
\[
 P=\Pi Q\Pi/s,\quad Y=\Pi Q\nu/s,\quad Z=\Pi Qx/s,\quad
 \beta=\nu\cdot Q\nu/s,\quad g=\nabla\log s=Y+AZ .
\]
Then
\[
 \operatorname{div}_\gamma(AX/u+Y-AZ)
 =\frac{b^2\sigma}{4u^2}+|AZ|^2-\frac{|AX|^2}{u^2}
                                     -|Y+bX/(2u)|^2 .          \tag{44.1}
\]
The corresponding integrated identity reads
\[
 E\big[|AX|^2/u^2+|Y+bX/(2u)|^2\big]
                   =E\big[b^2\sigma/(4u^2)+|AZ|^2\big].
\]
Thus the compensation term for the coercive form of the diagonal shear here is precisely the curvature-weighted normal tilt \(AZ\), with no unknown derivatives of the comparison. For \(Q=I\) this is tautological. A choice achieving \(Z\equiv0\) would already be an ellipsoid condition, not something to assume.

To verify (44.1), from \(Y\cdot X=1-u\beta,\ \nabla Z=P-A-Z\otimes g,\ \operatorname{div}_\gamma A=0\) the two divergences are
\[
 \operatorname{div}_\gamma Y=\operatorname{tr}(AP)-1+b\beta-Y\cdot g,
 \qquad \operatorname{div}_\gamma(AZ)=\operatorname{tr}(AP)-q-AZ\cdot g .
\]
Add \(D\log u=1-q-b/u-|AX|^2/u^2\) to their difference. In particular for \(\zeta=\log(s/u)\), one may integrate with a weight \(\psi(\zeta)\), the divergence correction being \(-E\psi'(\zeta)[|Y|^2-|AZ-AX/u|^2]\).

A companion identity retaining the comparison matrix error is
\[
\begin{aligned}
 E[2\|A-P\|^2+|AX|^2/u^2+|Y+bX/(2u)|^2+|AZ|^2]
   = E[b^2\sigma/(4u^2)+2|Z|^2-2bY\cdot Z+4 P Z\cdot g].
\end{aligned}
\]
Indeed subtract (44.1) after integration: the remaining identity \(E[\|A-P\|^2+|AZ|^2]=E[|Z|^2-bY\cdot Z+2PZ\cdot g]\) follows by subtracting the zero integrals of \(\operatorname{div}_\gamma(AZ)\) and \(\operatorname{div}_\gamma(PZ)\), using \(PX+uY=Z\) and \(\operatorname{div}_\gamma P=bY-AY-Z-Pg\).

These formulas are not a barrier without an appropriate choice of \(Q\) and a tilt bound. They are deliberately stated only when the scalar \(s\) is positive: separately taking divergent singular terms at \(s=0\) is not justified.

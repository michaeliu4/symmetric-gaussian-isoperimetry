# R126–128. A quantitative pressure budget and a direct angular obstruction at the upper stability edge

The setting is B044/G029, without using a local Lyapunov–Schmidt theorem. Fix \(n=d+1\ge3\). Assume a smooth compact centrally symmetric positively curved convex core with outward convention \(A=D\nu,\ H=\operatorname{tr} A=u-b,\ u=x\cdot\nu,\ b>0\), and ordinary even volume stability. Write \(E\) for normalized Gaussian surface averaging, \(D_\gamma=\Delta_\Sigma-X\cdot\nabla_\Sigma,\ L=D_\gamma+1+q,\ X=x-u\nu,\ G=|X|^2,\ t=|x|^2,\ q=|A|^2,\ \Pi=I-\nu\nu^\top\). We use \(T=E x\nu^\top=EA+bM\succ0,\ M=E\nu\nu^\top\), \(U=Eu,\ Q_0=E q,\ V=\operatorname{Var}u\). A superscript \(\circ\) on a matrix is the **ambient** traceless part, and all matrix norms below are Frobenius norms. Put
\[
 r-d/r=b,\quad e=r-U,\quad
 \delta=2r-(n+1)b=d(2/r-b),\quad
 S=E|A-(H/d)\Pi|^2+V/d .
\]
Here \(r\) is the positive pressure radius, not the position norm.

## R126. Finite estimates, including the anisotropic remainder

Recall the basic identities \(Lu=2u-b,\ L(x\nu^\top)=2A+b\nu\nu^\top,\ D_\gamma u=H-u q,\ D_\gamma(t/2)=d-t+bu\). We record the matrix versions of R27 and S80 to avoid any simultaneous diagonalization assumption. For each scalar pair \(f,g\), the summed bilinear form on \(f\nu,g\nu\) is \(E[\nabla f\cdot\nabla g-fg]\). Applying even stability to the rows of \(x\nu^\top-T\) gives
\[
 (3-Q_0)T^2-b(T+TM+MT)\succeq0.
\]
Diagonal entries in a T-eigenframe give \((n+2)b\le(3-Q_0)U\). More strongly
\[
 c=b/(3-Q_0),\qquad J=T-c(I+2M)\succeq0.
\]
Indeed the first left side is \((3-Q_0)(TJ+JT)/2\); the inverse Lyapunov map is positive by integrating \(e^{-sT}(\cdot)e^{-sT}\) from zero to infinity. To obtain the other inequality apply the same bilinear form to the rows of \((\nu-MT^{-1}x)\nu^\top\). The zero means follow from \(E\nu\nu^\top=M\); the trace is \(Q_0-1+b\operatorname{tr}(MT^{-1}M)\), since \(D_\gamma x=-x+b\nu\). Thus, writing
\[
 \mathcal D=\operatorname{tr}(MT^{-1}M)-1/U
           =\|T^{-1/2}(M-T/U)\|^2,
\]
integration of \(D_\gamma\log u\) gives
\[
 b\mathcal D\ \ge\ E(|AX|^2/u^2)+b(E(1/u)-1/U).                         \tag{126.1}
\]
In particular \(Q_0\le1-b/U\), also clear from dilation stability. Since \(Q_0=(U-b)^2/d+S\), \(U>b\) implies \(U\le r\). The exact cubic subtraction B044 reads
\[
 (b/r)e+\frac{3r-2b-e}{d}\,e^2+US+(3-Q_0)\operatorname{tr}J=\delta.      \tag{126.2}
\]
This follows by evaluating \(3z-z(z-b)^2/d\) at r and \(r-e\). In particular \(\delta\ge0\) or \(b\le2/\sqrt{n+1}\), with equality implying \(e=0\). The integrated drift for t gives
\[
 B:=E[(x-r\nu)(x-r\nu)^\top]=I+(r^2-1)M-(2r-b)T,\qquad
 \operatorname{tr}B=(2r-b)e=EG+V+e^2.                                      \tag{126.3}
\]
Here \(E xx^\top=I-M+bT\) follows by the coordinate drift. Hence equality at the cap is round. Also, for \(Y=A-\Pi/r\),
\[
 r^2 E|Y|^2=r^2 Q_0-2r(U-b)+d\le e(2r-rb/U)\le(2r-b)e .                 \tag{126.4}
\]

The added anisotropic restriction is
\[
 \Lambda M^\circ=B^\circ+(2r-b)J^\circ,\qquad
 M-T/U=(1-2c/U)M^\circ-J^\circ/U,\quad
 \Lambda=r^2-1-2(2r-b)c.                                                    \tag{126.5}
\]
This is direct substitution and \(M-T/U\) is already traceless. One may use \(\|B^\circ\|\le\sqrt{1-1/n}\operatorname{tr}B\) and the analogous estimate for J. In particular, whenever \(\Lambda\ne0\), equations (126.2)–(126.5) bound \(\mathcal D\) explicitly in terms of the budget entries by \(T\succeq cI\).

Let \(L_*=\max|x|\) and \(G_*=\max G\). The finite bound
\[
 \Big[(1-\sqrt{G_*})_+^2(2r-b)-e\Big]e
             \le b(r^2L_*^2+U^2/2)\,\mathcal D                                 \tag{126.6}
\]
requires no upper curvature input. Indeed by centered dilation stability \(Q_0\le1-b/U-2V/U^2\), hence \(2V/U^2\le b\mathcal D\). Also
\(\|X\|_2\le rL_*\sqrt{b\mathcal D}+\sqrt{G_*}\sqrt{(2r-b)e}\)
by (126.1), (126.4), and \(X=rAX-rYX\). Take the Euclidean length with the other two entries \(\sqrt V,e\) in (126.3) and use the triangle inequality.

## R127. Quadratic sharpening at a fixed-rank cap

Consider a sequence in fixed n with \(b\to 2/\sqrt{n+1}\), so \(r\to r_0=\sqrt{n+1}\) and \(\delta\to0\). We prove \(e=O_n(\delta^2)\) and derive the leading relation to a quadratic harmonic, before using R128 to exclude nonround sequences. All assertions are conditional on this fixed-rank regime; no numerical separation from the cap is inferred uniformly in n.

The elementary bounds (126.2) imply \(e,S,\operatorname{tr}J=O_n(\delta)\); hence \(Q_0\to d/r_0^2,\ c\to r_0/(n+2),\ \Lambda\to n(n-2)/(n+2)>0\). From (126.5),
\(M^\circ,T^\circ=O_n(\delta)\) and \(\mathcal D=O_n(\delta^2)\).

To see \(G_*\to0\) without regularity or local uniqueness assumptions, \(u>b\) supplies a centered inball of radius b. At a longest pole \(L_*v\), central symmetry gives \(|\nu\cdot v|\le u/L_*\) throughout the boundary. Thus
\[
 c^2\le(v^\top T v)^2\le(1+br)r^2/L_*^2
\]
by Cauchy, \(E xx^\top=I-M+bT\) and \(E u^2\le E t\le r^2\). Hence \(L_*\) stays bounded. The radial parametrization \(x=\ell(\theta)\theta,\ |\theta|=1\) has Lipschitz constant for \(\ell\) at most \(L_*^2/b\), and the normalized E density relative to uniform spherical probability is proportional to \(\ell^n e^{-\ell^2/2}/u\), uniformly bounded below. Consequently \(\eta=\max|\ell-r|\to0\) by (126.3): a spherical cap of geodesic radius \(\eta b/(2L_*^2)\) at a maximizer has \(|\ell-r|\ge\eta/2\). This gives \(\eta=O_n(e^{1/(n+1)})\). The inball of radius \(r-\eta\) and outer radius \(r+\eta\) imply \(G_*\le4r\eta\). Now (126.6) proves \(e=O_n(\delta^2)\). The radial parametrizations are \(C^1\)-close to \(\theta\mapsto r_0\theta\), with outward normals uniformly close to \(\theta\) and E densities tending uniformly to one.

For a nonround sequence set \(w=u-r,\ \sigma=\sqrt V\). All little-o errors are along this sequence. Equations (126.3)–(126.4) and \(G_*\to0\) give \(E A(X,X)=EG/r+o(e)\) by Cauchy and \(\|AX-X/r\|_2=o(\sqrt e)\). The exact drift identity
\[
 \operatorname{Var}t=2EG+b^2 V+b E A(X,X)
\]
follows by testing \(D_\gamma(t/2)\) against t and u. Since \(t-r^2=2rw+w^2+G\), the last two terms together have norm \(o(\sqrt e)\). Hence
\[
 EG=(2n+o(1))V,\qquad (2r-b)e=(2n+1+o(1))V.                              \tag{127.1}
\]
In particular \(\sigma\asymp\sqrt e>0\).

Under radial parametrization, \(w/\sigma\) has uniform spherical mean \(o(1)\), second moment \(1+o(1)\), and spherical Dirichlet energy \(2n+o(1)\) by \(\nabla_\Sigma w=AX\), (127.1), and the metric convergence. It is even. The degree-two spectral gap on the unit sphere and the gap to degree four therefore imply, passing to a subsequence, strong \(H^1(S^{n-1})\) convergence to \(F=\theta^\top W\theta\) with W a fixed symmetric traceless matrix, \(\int F^2=1\). We use uniform probability in all such sphere integrals.

Also, \(E[X\nu^\top]=n E[w\nu\nu^\top]+o(\sigma)\). Indeed \(X=r\nabla_\Sigma w+o_{L^2}(\sigma)\), and integration by parts gives
\[
 E[\nabla_\Sigma w\,\nu^\top]=E w[(x-b\nu)\nu^\top-A].
\]
Replace x by \(r\nu\) and A by \(\Pi/r\) with \(O(e)\) error, then use \(r(r-b)+1=n,\ Ew=-e\). Consequently
\[
 M-T/U=-\frac{2r_0}{n(n+2)}\sigma W+o(\sigma),
 \qquad
 \mathcal D\sim\frac{2r_0}{n+2}\,V
      \sim \frac{4n}{(n+2)(2n+1)}e .                                       \tag{127.2}
\]
This uses \(\int F\theta\theta^\top=2W/[n(n+2)]\), \(\|W\|^2=n(n+2)/2\), and \(T\to r_0 I/n\). Equations (126.5), (126.2) give
\[
 J^\circ=-\frac{2(n+1)(n-2)}{n(n+2)^2}\sigma W+o(\sigma),\qquad
 \operatorname{tr}J\le \frac{n+1+o(1)}{2(n+2)}\,\delta.                       \tag{127.3}
\]
Indeed \(B=O(e)\) in (126.5) and the limiting coefficient of \(J^\circ\) in \(M-T/U\) is \((n+2)/(r_0(n-2))\). As an intermediate consequence,
\[
 \limsup e/\delta^2\le
 \frac{(n-1)(n+2)(2n+1)r_0}{16n(n-2)^2}.
\]
This is an implication along a hypothetical nonround sequence, not a sharpness assertion.


## R128. Direct nonround exclusion near the upper edge

There is no nonround sequence as in R127. Thus for each fixed \(n\ge3\) there exists an interval immediately below (and including) \(2/\sqrt{n+1}\) in which every such compact stable core is round. This is a direct alternative to the previously recorded [B032 local edge analysis](B032-UPPER-PRESSURE-EDGE-LOCAL-RIGIDITY.md), not a classification farther from the edge.

First we have strong \(L^2\) convergence under the R127 radial parametrizations:
\[
 \frac{Y}{\sigma}\longrightarrow
 \mathcal Y=-\frac{2\Pi_0 W\Pi_0-F\Pi_0}{r_0^2},\qquad
 \Pi_0=I-\theta\theta^\top .
\]
For the weak identification, \(X/\sigma\to\nabla_S F\) in \(L^2\) by R127. The ambient derivative satisfies \(d_\Sigma X=\Pi-uA-\nu(AX)^\top\), so \(d_\Sigma X/\sigma\) is bounded in \(L^2\). The \(C^1\) convergence of the charts and weak differentiation give
\[
 (\Pi-uA)/\sigma\ \rightharpoonup\ r_0^{-1}\nabla^2_S F.
\]
Indeed the left side is the tangential projection of \(d_\Sigma X/\sigma\), which in local charts is the weak derivative of the ambient vector \(X/\sigma\) composed with the inverse chart differential. Since \(\Pi-uA=-uY-(w/r)\Pi\), the result follows from \(\nabla^2_S F=2\Pi_0W\Pi_0-2F\Pi_0\).

For convergence of norms use
\[
 r^2 E|Y|^2=2re-r^2\left[b(E(1/u)-1/r)+E|AX|^2/u^2\right].
\]
This is just (126.4) before its estimate, with the integrated log identity. Now \(E(1/u)-1/r=e/r^2+V/r^3+o(e)\), and \(E|AX|^2/u^2=EG/r^4+o(e)\). By (127.1) this gives \(r^2 E|Y|^2=(2n-1+o(1))V\). On the other hand
\[
 r_0^4|\mathcal Y|^2=4\operatorname{tr}W^2-8\theta^\top W^2\theta+(n+7)F^2,
\]
whose mean is \((n+1)(2n-1)\). The matching norms and uniform convergence of the area densities give the stated strong convergence.

Next \(Lw=-r|Y|^2\) exactly, by \(\operatorname{tr}Y=w\). Pair this with \(L(x\nu^\top)=2A+b\nu\nu^\top\) by self-adjointness and take the traceless part:
\[
 \frac{\delta}{d} E[w(\nu\nu^\top)^\circ]
 = 2E[wY^\circ]+rE[|Y|^2(x\nu^\top)^\circ].                              \tag{128.1}
\]
The left matrix expectation divided by \(\sigma\) tends to \(2W/[n(n+2)]\ne0\); the right side is \(O(\sigma^2)\), so \(\delta=O(\sigma)\) as well as \(\sigma=O(\delta)\). Pass to a subsequence with \(\delta/\sigma\to\ell\in(0,\infty)\).

For clarity, the sphere moments give
\[
 \int F^2(\theta\theta^\top)^\circ
   =\frac{8(W^2)^\circ}{n(n+2)(n+4)},\qquad
 \int(\theta^\top W^2\theta)(\theta\theta^\top)^\circ
   =\frac{2(W^2)^\circ}{n(n+2)} .
\]
These follow by the ordinary fourth and sixth Gaussian moments divided by the corresponding radial moments. Expanding \(\Pi_0 W\Pi_0\) gives
\[
 \int F\mathcal Y^\circ=\frac{8(W^2)^\circ}{n(n+2)(n+4)},\qquad
 r_0^2\int |\mathcal Y|^2(\theta\theta^\top)^\circ
    =-\frac{8(W^2)^\circ}{n(n+2)(n+4)}.
\]
Divide (128.1) by \(\sigma^2\); the limiting equation is
\[
 \ell W=\frac{4(n-1)}{n+4}(W^2)^\circ .
\]
Since W is nonzero and traceless, its spectrum consists of two roots \(\xi>0>\zeta\) with \(\xi+\zeta=(n+4)\ell/[4(n-1)]\). If the positive root has multiplicity j then \(\zeta=-j\xi/(n-j)\), and hence
\[
 \xi\ge\frac{n+4}{4(n-2)}\ell .
\]
But (127.3) and \(J\succeq0\), tested on a positive eigenvector, give
\(\xi\le(n+2)\ell/[4(n-2)]\), a contradiction. In particular, equal-multiplicity quadratic blocks cannot evade this argument by making the traceless square zero: the matrix budget has already forced \(\ell>0\).

Only stationarity, even volume stability, smooth compact geometry and finite-dimensional spherical harmonic moments enter. The argument requires no uniform curvature bounds, Gauss-coordinate estimates, computer-assisted proof, or analytic branch parametrization. It gives no effective numerical neighborhood for the final nonround exclusion.

**Internal independently checked calculations:** the coordinator verified both matrix stability tests and the Lyapunov inversion, the exact Gaussian drift/variance identities, the finite radial bounds, the strong curvature limit and the opposite strict moment/PSD eigenvalue constants. The fixed-rank near-cap rigidity is alternative to B032's earlier conclusion, not an additional profile theorem or a novelty claim.

## R129. Uniform separation at fixed rank measured by mean support

An immediate consequence, not requiring a positive lower bound on b, is the following. At each fixed \(n\ge3\) there exists \(c_n>0\) such that **every nonround** core under R126 (even permitting \(b=0\)) satisfies
\[
                              r-U\ge c_n .
\]
This is a uniform isolation in that scalar variable, not an explicit numerical value or a profile classification. Only the core rank is fixed.

Suppose otherwise that \(e\to0\) along nonround cores. By the cap, pass to limits \(r\to r_*,\ b\to b_*\) in a compact interval, \(r_*^2\le d+2\). At \(b=0\), the estimate \(Q_0\le1\) follows directly from \(D_\gamma\log u\), so \(U\le r\) and (126.3)–(126.4) remain valid at zero. By (126.3), \(T-rM=O(\sqrt e)\), hence \(B=I-n M+O(\sqrt e)\), since \(r(r-b)=d\). Thus \(M\to I/n,\ T\to r_* I/n\). The smallest support of K is at least \(\sqrt{\lambda_{\min}(E xx^\top)}\to r_*/\sqrt n>0\), by symmetry and the support-plane inequality. The same longest-pole argument as in R127 applies using \(\lambda_{\min} T\) in place of c. Consequently both radii are controlled independently of b, the radial charts are \(C^1\)-close to the limiting sphere, and \(G_*\to0\).

Repeating the drift and angular Dirichlet calculation of R127 with \(r_*,b_*\) in place of the cap pair gives
\[
 EG=(r_*(2r_*-b_*)+o(1))V=(r_*^2+d+o(1))V.
\]
The angular mean of \(w/\sqrt V\) tends to zero, its squared norm to one, and its angular Dirichlet energy to \(r_*^2+d\). The first nonconstant even harmonic therefore requires \(r_*^2+d\ge2n\). This forces exactly the upper cap \(r_*^2=d+2\), already excluded by R128. This argument away from the upper cap actually requires only stationary smooth convex symmetric cores and the indicated pressure range, not stability, once the latter range is given.

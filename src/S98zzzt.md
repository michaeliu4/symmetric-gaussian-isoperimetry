# S98zzzt. A compensated cross test, a one-sided radial moment, and a biased center

**Scope.** This is a family of ordinary tests on the smooth compact centrally symmetric stationary convex core, not a pressure exclusion. Use the Gaussian drift, orientation, ordinary even stability and positive support of S98zo/zk, and for the numerical corollary also the spare-line odd test on \(pY\) used in S98zzza §4. Here \(Y\) is position, \(p=a(Y\cdot\nu)=au,\ a=1/Eu,\ \epsilon=a^2,\ B=b/a,\ X_*=a\Pi Y,\ D=|X_*|^2,\ S=E|Y-\nu/a|^2,\ D_*=\epsilon S>0,\ \ell=|Y|^2-E|Y|^2,\ L=\epsilon\ell,\ D=1+D_*+L-p^2\). Assume \(B>0,\ r=1+BL/4>0\).

## 1. Polarize first, then account for the two signed means

In this note h denotes support displacement, not the S98zzzb gradient coefficient. Put \(h=p-1,\ F=h/\epsilon,\ \phi=(r^{-2}-p^{-2})/(2\epsilon),\ z=\epsilon p\phi,\ W=a\nabla(F-B\ell/4)/p^2,\ v=EF^2/S,\ \xi=EF\ell/S,\ k=E\ell^2/S\). Write
\[
 c_i=E(p^i\phi)/D_*,\qquad l_i=E(p^i\ell)/D_*,\qquad l_1=\xi.
\]
For any positive semidefinite matrix with entries \(\alpha,\delta;\delta,\beta\), add to the S98zo moving frame the negative of the ordinary quadratic form on \(p\phi,p\ell\) times \(\epsilon\), contracted against that matrix. Compared to S98zzzb §§1–2 the only new term on the left is
\[
 2\delta z[B(L-2h)+4p^2 W\cdot X_*].                              \tag{T.1}
\]
In the notation \(A,C,E_0\) of that note this adds \(8\delta p^2 z\) to C and \(2\delta Bz(L-2h)\) to \(E_0\). This uses the same global fields, not a pointwise choice of \(\delta\).

Indeed \(\mathscr D\ell=-2\ell+2Bh,\ \nabla p=a(p^2W+B X_*/2)\). The support conjugation in S98zk gives
\[
 \begin{aligned}
 -\epsilon\mathcal Q(p\phi,p\ell)
 &=\epsilon E p^2[(2-ab/p)\phi\ell-\nabla\phi\cdot\nabla\ell]\\
 &=E z[B(2ph-L+2D)+4p^2 W\cdot X_*]\\
 &=E z[B(L-2h)+4p^2 W\cdot X_*]+2B\epsilon D_*^2 c_1 .
 \end{aligned}
\]
There is no boundary term. This calculation integrates the whole mixed term; no derivative of the taper occurs here. For the pure radial term only, use the S98zzzb taper, or its Lipschitz variants with the same credit \(2B\epsilon D_*^2 \xi\). The two credits are each used **once**, with the sign shown even if \(c_1<0\).

In the right side use S98zk (zk.2) before its scalar completion, or just test both centered fields \(p(f-Epf)\) and polarize. The part lost on replacing \(Ep^2+ab/2\) by 1 is a nonnegative quadratic in the two means because the whole matrix is positive semidefinite. After moving both credits across, the charge divided by \(2\epsilon D_*^2\) is at most
\[
 \alpha(2c_1c_2-c_1^2)
 +2\delta[c_1(l_2-B)+(c_2-c_1)\xi]
 +\beta(2\xi l_2-\xi^2-B\xi).                                  \tag{T.2}
\]
No spectral projection or inverse-Schur gain has been used. In particular this is compatible with a spectral split on the odd vector \(H_0\), independent of the choice of its global multiplier. It is not an extra credit on top of any earlier scalar charge.

## 2. A tilted cubic supporting the two means

For §§2–4 suppose
\[
 1.14\le B\le1.40,\quad 0<D_*\le.36,\quad
 0<\epsilon\le.052,\quad b\le.262,\quad v\le.75.                 \tag{T.3}
\]
These conditions do not specify a dimension and must be checked when applied. In particular \(r\ge.524\). The dimensionless quantities
\[
 y=c_1/B^2,\quad z_2=c_2/B^2,\quad x=\xi/B,\quad q=l_2/B
\]
satisfy
\[
 z_2\ge-k/32,\qquad .55y+.45z_2\le (3.66/32)k-.36875x .          \tag{T.4}
\]
The first bound is S98zzzc §3, by completing the square in \((p-r)/r\). The second uses a small bias towards the first mean: its negative \(1/p\) curvature pays the positive second displacement without adding a separate variance term.

Pointwise the needed inequality, with \(t=r-1\), is
\[
 (p^2/r^2-1)(.55/p+.45)
 \le 2h-2t+3.66t^2-2.95ht .
\]
The linear terms integrate to zero, leaving exactly (T.4). After clearing \(pr^2\), the right minus left becomes
\[
 f=-.45p^3+(-2.95r^3+4.95r^2-.55)p^2
       +r^2(3.66r^2-6.37r+1.16)p+.55r^2.
\]
For fixed r, \(f(0)>0\), and except at \(r=1\) there is just one positive root. Indeed for \(r\ge1.6\) the linear coefficient is positive, so use Descartes. For \(.5\le r\le1.6\) the degree-ten polynomial \(-2\cdot10^7\operatorname{disc}_p(f)/(r^2(r-1)^2)\) is positive. Its Bernstein coefficients on the three intervals cut at \(.5,.95,1,1.6\) are respectively all greater than \(36615,24992,52299\). At \(r=1\), use \(f=(p-1)^2(.55-.45p)\) and \(p^2\le1.36\).

It thus suffices to test the largest possible p at fixed r. From \(p^2\le1.36+4(r-1)/B\) this is bounded by the value on \(r=1+c(p^2-1.36)\), with \(c=.35\) below 1 in r and \(c=.285\) above 1. After substitution the resulting polynomials are degree nine in p. For the first, the Bernstein minima on intervals cut at \(0,1,1.1,1.2\) exceed \(.000758,.000106,.000159\). For the second use \([1.1,1.5]\) with minimum \(>.000332\); at \(1.5\) the ordinary Taylor coefficients are all \(>.00365\). These short sign checks can be reproduced by expansion alone: for \(P(l+(u-l)s)=\sum a_i s^i\) of degree m the j-th coefficient is \(\sum_{i=0}^j a_i\binom ji/\binom mi\). No sampling is used.

## 3. Small radial correlation improves the mixed mean

One has \(1.92\le k\le2.018,\ 0\le x\le1.08\). Indeed \(E Lh\ge0\) by the drift of L paired with h and \(\nabla h\cdot\nabla L\ge0\) by convexity. Now \(k=2(1-\epsilon v)+B\epsilon\xi,\ \xi^2\le vk\), giving the bounds as in S98zzzp.

We claim
\[
 0\le q\le\min\{1.053,\,2x+.45\}.                               \tag{T.5}
\]
The first upper bound follows by the single spare-line odd trace on \(pY\): \(l_2\le B(1+\epsilon(\xi-v))\le B(1+\epsilon k/4)\) by S98zzza §4; nonnegativity also follows by pairing the drift of L with \(p^2\), since \(Eh p^2\ge0\).

For the other upper bound no stability is needed. Write \(Q^2=EL^4/(\epsilon D_*)\). The radial drift gives
\[
 EL^4=B\epsilon EL^3h+6\epsilon EL^2D,\quad
 EL^3=B\epsilon EL^2 h+4\epsilon ELD,\qquad ELD=EL^2-ELp^2\le EL^2 .
\]
Use \(D=D_*+L-2h-h^2\) in the first equality and absorb \(B L^3h-6L^2h^2\le B^2 L^4/24\). By Cauchy,
\[
 (1-b^2/24)Q^2\le6\epsilon[(D_*+4\epsilon)k+(2-B\epsilon)\sqrt v Q].
\]
Thus \(Q^2<.87\), even with \(2-B\epsilon\) increased to 2.

The negative part does not cost a tail estimate: \(E Lh_-^2\le0\) by pairing L with \(h_-^2\), since the derivative term and \(E h h_-^2\) have the same favorable sign. The function \(h_-^2\) is \(C^{1,1}\), and all integrations here are valid at zero. Also
\[
 (L-.45)_+ h_+^2\le.20 L^4 .
\]
For this use \(p\le s=\sqrt{1.36+L}\) when \(L>.45\). Then \(.2(s^2-1.36)^4-(s^2-1.81)(s-1)^2\) has coefficients in ascending powers of \(s-1.4\)
\[
 .00192,-.08416,1.00968,9.35616,23.01472,21.5936,9.888,2.24,.2.
\]
For nonnegative arguments the first three terms suffice by their discriminant, and on \([-.06,0]\) the quadratic term dominates the adverse higher odd terms. Therefore
\[
 q-2x=\frac{ELh^2}{B\epsilon D_*}
 \le(.45v+.20Q^2)/B<.45,
\]
which proves (T.5).

## 4. Prices with and without the cross correction

Assume \(\alpha=.85,\ \rho=\beta/B^2\in[.08,.16]\). The following upper bounds are on the charge divided by \(D_* B^4 EL^2\):
\[
 \begin{array}{c|cc}
 w=\delta/B&\rho\le.15&\rho\le.16\\\hline
 0&.06435&.06435\\
 .05&.05690&.05930
 \end{array}
\]
This does not assert the pointwise lower sign for either field. In particular the second row must include (T.1) even on the taper tail.

For direct verification set \(Y_0=\alpha y+w x,\ Z_0=\alpha z_2+w(q-1),\ H=w^2/\alpha\). The right side of (T.2) divided by \(B^4\) is
\[
 \frac{2Y_0Z_0-Y_0^2}{\alpha}
 +(\rho-H)(2xq-x^2)-\rho x+2Hx .
\]
For \(Z_0\le0\) bound the numerator by \(Z_0^2\); if positive use the upper support of \(.55Y_0+.45 Z_0\), since a positive numerator also requires \(Y_0>0\). By (T.4) an upper bound on the numerator is
\[
 \max\left\{(\alpha k/32+w(1-q))_+^2,\
 \frac{[\alpha(3.66 k/32-.36875x)+w(.55x+.45(q-1))]_+^2}{1-.55^2}\right\}.
\]
Include the factor \(2/k\) for the final price. The expression is affine in \(\rho\), convex in q, and has no larger positive value at interior k than at the endpoints. For k, use the perspective of each positive-part square if the remainder is nonnegative; however, \((\rho-H)(2xq-x^2)-\rho x+2Hx\) need not be positive. For this last point, if that remainder is negative, any positive price of the form \(((A k+B')_+^2+C)/k\), \(A\ge0,\ C<0\), either is convex on the active piece or strictly increasing there by differentiation; its cutoff has nonpositive value. Hence only k endpoints matter for an upper bound on positive prices.

For clarity the elementary checks are as follows. Evaluate at \(k=1.92,2.018\), at \(\rho=.08,.15,.16\), and on the three edges of (T.5): \(q=0\), \(q=.45+2x\) up to \(x=.3015\), \(q=1.053\) thereafter. The upper bounds in those three cases, maximized across the two k endpoints, are
\[
\begin{array}{c|c|ccc}
w&\rho&q=0&.45+2x&1.053\\\hline
0&.08,.15,.16&.064342&.064342&.055749\\
.05&.08&.050430&.056481&.040064\\
.05&.15&.050430&.056891&.056891\\
.05&.16&.050430&.059295&.059295
\end{array}
\]
Each entry is just the endpoint or vertex evaluation of a quadratic on each side of the affine cut, dropping a vertex outside its interval. All derivations are conditional only on the stated stability, drift and numerical hypotheses, not any particular contact rank.

## 5. The zero-cross corollary needs no small-v estimate

For the first row (\(w=0\)) we can replace \(v\le.75\) by **\(k\ge1.90\)** alone. This applies if \(\Lambda\le .10D_*\) by \(2E(p-1)^2\le\Lambda\). Indeed §2 and \(q\le1.053\) do not involve v. For the positive support of the weighted mean the upper bound before the factor \(2/k\) is
\[
 \frac{.85}{1-.55^2}[(3.66/32)k-.36875 x]_+^2+
 \rho(1.106x-x^2).
\]
Its derivative at zero is negative since
\(2(.85)(3.66/32)(1.90)(.36875)/(1-.55^2)>.195>.16(1.106)\).
Thus on the active part its maximum is at zero or at the cutoff, by quadraticity; off that part only the radial term remains. That term, even with the negative alternative \(.85(k/32)^2\) added, gives below .056 after the factor \(2/k\). The value at zero is at most \(2(.85)(3.66/32)^2(2.018)/(1-.55^2)<.06435\), as required. No fourth moment or shifted odd projection is used in this version.
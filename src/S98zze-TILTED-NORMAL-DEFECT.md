# S98zze. Tilt the normal field before ordinary stability

**Scope.** At a T133 positive maximizing paired-hazard contact, with R165, R172–173 hypotheses and \(.20\le b\le.22\), all essential ranks obey
\[
 \boxed{\quad L\ge.10\ \Longrightarrow\ L<1.05T,\qquad T<.320.\quad}
\]
The last conclusion is unconditional on L, using R176. These are necessary bounds, not a pressure exclusion. The geometric price is a tilt of the entire normal field by a function of the dilation mode. Unlike S98zzd's odd-gap argument, the tilt needs only ordinary even stability; there is no new lower bound assumed on the odd spectrum or on the support.

## 1. The exact price

Retain S98zzd notation \(A=d\nu,\ H=u-b,\ u=x\cdot\nu,\ q=|A|^2,\ S=E\nu\nu^\top,\ M=EA,\ Z=EA^2,\ F=Ex\nu^\top=M+bS,\ p=au,\ a=1/Eu,\ B=ab\). Put
\[
 \Lambda=1-Eq-B=b^2 L,\quad T=E\operatorname{tr}A(A-a\Pi)^2/b,\quad
 C=SF^{-1},\quad R=\operatorname{tr}(Z-S+bSF^{-1}S)\ge0 .
\]
For any odd scalar f, applying centered ordinary stability to the entries of \(f\nu-E(f\nu)\) if the mean vanishes gives \(E(|\nabla f|^2-f^2)\ge0\) when \(E(f\nu)=0\). Thus for arbitrary odd f this last form is bounded below by \(-b E(f\nu)^\top F^{-1} E(f\nu)\): subtract \(x\cdot F^{-1}E(f\nu)\) and use \((\mathscr D+1)x=b\nu\). In particular R is nonnegative by summing at \(f=\nu_i\), and \(Z\succeq S-bSF^{-1}S\) by polarization.

Suppose \(Z\preceq cM\) with \(bc<1\), hence \(S\preceq cF\) by evaluating on generalized eigenvectors of \((S,F)\), as in S98zzc. For a real Lipschitz weight \(w=w(p)\) write
\[
 \mathcal H=2w^2-(w+pw')^2,\quad h=|\nabla\log p|^2,\quad V=E(w-1)^2.
\]
Then
\[
 \boxed{\quad
 R\ \ge E[(\mathcal H-1)h]
    +B E\frac{(p-w)^2-(p-1)^2}{p}
    -2\sqrt{bc V(\Lambda+R)}-bc V .\quad}                           \tag{E.1}
\]
Indeed \(\mathscr D\log p=1-q-B/p-h\), so \(\Lambda=Eh+B(E p^{-1}-1)\). Testing at \(w\nu_i\) and summing, the left side of the odd inequality before the regression correction equals
\[
 E(|\nabla w|^2+(q-1)w^2)
      =-E\mathcal H h - B E(w^2/p).
\]
Set \(P_w=E(w-1)\nu\nu^\top\). Thus \(b\operatorname{tr}(S+P_w)F^{-1}(S+P_w)\ge E\mathcal H h+B E(w^2/p)\). Since
\[
 \operatorname{tr}(S-aF)F^{-1}(S-aF)
       =\operatorname{tr}SF^{-1}S-a=(\Lambda+R)/b ,
\]
we get
\[
 E|(C-aI)\nu|^2=\operatorname{tr}(S-aF)F^{-1}S F^{-1}(S-aF)
       \le c(\Lambda+R)/b .
\]
Hence the mixed term after subtracting \(2B E(w-1)\) is bounded above by \(2\sqrt{bc V(\Lambda+R)}\). The pure \(P_w\) price is at most \(bcV\) by \(F^{-1}\preceq cS^{-1}\) and the Schur inequality \(P_w S^{-1}P_w\preceq E(w-1)^2\nu\nu^\top\). This proves (E.1) without commuting any matrices.

## 2. A relative dilation gain

Assume \(L\ge.10\), so \(\Lambda\ge.004\). By R172 take \(c=.782,\ bc\le.17204\). R173 gives \(a^2d<1.33\), and
\[
 .10\le a\le .22(1-.10/1.787-.118\cdot.04)<.207.
\]
Use \(\epsilon=a^2,\ t=a^2|x|^2,\ t_0=1.7^2,\ \delta=\epsilon d\). A radial tail estimate needed below is
\[
 E(t-t_0)_+<.000085,\quad
 E(t-t_0)_+^2<.0000185,\quad E(t-t_0)_+^2/\epsilon<.000431 .      \tag{E.2}
\]
For \(j\ge1\) pair \(\mathscr D t=2(\delta+Bp-t)\) with \(t^j\) and use \(|\nabla t|^2=4\epsilon(t-p^2)\). Pointwise
\(Bp-2j\epsilon p^2/t\le b^2t/(8j)\), whence
\[
 Et^{21}\le1.3784\prod_{j=1}^{20}\frac{1.33+2j\epsilon}{1-.0484/(8j)} .
\]
The product including its prefactor is below \(7496,\ 7\,778\,000\) respectively at \(\epsilon=.01,.207^2\). The bound after division by \(\epsilon\) is convex by expansion with positive coefficients. Apply \((t-t_0)_+^k/t^{21}\le(t_k-t_0)^k/t_k^{21}\), \(t_k=21t_0/(21-k)\), for \(k=1,2\). This proves (E.2) by rational arithmetic.

Let \(x_0=p-1\) and set \(w=1-f\), where
\[
 f=.182x_0+.035(x_0)_+^2+.07(x_0)_+^4\qquad(p\le 1.7)
\]
and continue by the tangent line at \(p=1.7\), with slope \(D=.32704\) and secant \(K=f(1.7)/.7=.23051\).
Then
\[
 \mathcal H-1\ge.3264-2D^2(p^2-t_0)_+,\qquad
 (p-w)^2\ge 1.3264(p-1)^2 .
\]
For the first inequality on \(p\le1\), \(\mathcal H=1.182^2-2\cdot.182^2p^2\). On \(0\le x_0\le.7\), the degree-eight Bernstein coefficients of \(2w^2-(w+pw')^2\) over the two intervals cut at .25 have minima \(>1.32649,1.32667\), respectively (affinely rescale each interval to \([0,1]\) and replace each power \(x^i\) by \(\binom ji/\binom8i\) at index j). Beyond the cut at 1.7 the expression decreases linearly in \(p^2\) with slope \(-2D^2\), yielding the stated bound. The second follows from \(f/(p-1)\ge.182\).

Convexity gives \(h=|AX|^2/u^2\le|X|^2=(t-p^2)/\epsilon\), \(X=x-u\nu\). Thus the negative tail piece in \(\mathcal H\) costs at most
\[
 \frac{D^2}{2\epsilon} E(t-t_0)_+^2<.0058\Lambda.
\]
By ordinary stability \(\operatorname{Var}p\le\Lambda/2\). Since \(|f|\le K|p-1|\) below 1.7 and \(f=K(p-1)+(D-K)(p-1.7)\) above it, (E.2) yields
\[
 V\le \frac{K^2}2\Lambda+
  K(D-K)\frac{.7}{1.7} E(t-t_0)_+
 +\frac{D^2-K^2}{4t_0}E(t-t_0)_+^2<.02681\Lambda .
\]
Use \(\Lambda=Eh+B E[(p-1)^2/p]\) in (E.1). With \(\rho=R/\Lambda\),
\[
 \rho\ge.3264-.0058-.17204\cdot.02681
       -2\sqrt{.17204\cdot.02681(1+\rho)} .
\]
The right side exceeds .1691 at \(\rho=.168\) and is decreasing. Hence
\[
                         R>.168\Lambda.                             \tag{E.3}
\]

## 3. Payment and consequence

The last part of S98zzd §2 required only \(M\) with spectrum in \([.096,.518]\) and \(M^2\preceq S\preceq1.046M\), both true here by R165, R172 and \(S\preceq.782 F\). In particular the inverse tangent there gives
\[
 \Lambda+(1-B)^2 R\le b\,\operatorname{tr}(Z-aM)(M-bZ)^{-1}(Z-aM)
                     \le b^2 T/(1-bc).
\]
Combining with (E.3) proves \(L/T\le1/[(1-.17204)(1+.168\cdot.9516^2)]<1.05\). In particular \(T\ge.10\) implies \(L\le1.05T\) whether \(L\ge.10\) or not.

For \(T<.320\) apply precisely the two scalar checks of R176 §3 to \((\ell,\tau)=(1.05,.320)\). In the first, \(1-C-\ell J_+>.41664\) and the final margin is \(>.0000427\). In the second the same Bernstein coefficients at the same degrees, on the same intervals, have minima \(>.45569,\ .00018947\) for the two tests, respectively. This is a direct additional row, not a reoptimization. For a slightly looser \(T<.321\) no extra arithmetic is needed: interpolate \(1/T\) between the R176 bounds .316,.324 with weights \(3/8,5/8\), using the positive common denominators in both affine comparisons. The first two sections above use only the stated elementary constants, an eighth-degree polynomial and the radial moment product. Neither statement alone supplies a pressure exclusion.

**Independent cold check.** Coordinator rederived the weighted odd test using the ordinary even functions (f
u_i), checked the matrix orientation and the Schur steps, and independently verified the radial recurrence and the piecewise polynomial/tail accounting. Separate BigInt rational scripts check the two degree-eight Bernstein segments and the additional R176 row. They give radial tail bounds (<.000084510,.000018433,.000430172), polynomial minima (>1.32649760,1.32667544), variance ratio (<.026783661), and final low-y/high-y margins (>.0000427304,.0001894791). The resulting necessary bound is (T<.320); it is not a price-ledger closure. In particular (L<.336) everywhere in the stated pressure band: if (Tge.10), use (Lle1.05T); otherwise use R176's (Lle1.211T).

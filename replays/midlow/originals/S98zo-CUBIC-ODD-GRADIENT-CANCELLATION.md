# S98zo. The cubic integrating factor for the paired moving frame

**Scope.** This is an exact analytic reduction and not yet a pressure exclusion. Work on a smooth compact centrally symmetric strictly star-shaped Gaussian CMC core \(A=d\nu,\ H=u-b,\ u=x\cdot\nu>0,\ X=x-u\nu,\ \Pi=I-\nu\nu^\top,\ q=\mathrm{tr}\,A^2,\ G=|X|^2,\ E\) normalized Gaussian boundary area. The uses of spectral gaps or positivity of \(A\) below are stated separately.

Set
\[
 a=1/Eu,\quad p=au,\quad B=b/a,\quad F=(p-1)/a^2,\quad
 \ell=|x|^2-E|x|^2,\quad L=a^2\ell,\quad Z=F-B\ell/4 .
\]
Take any constant real matrix \(K\), not necessarily symmetric, and put
\[
 H_0=Kx-\nu/(ap),\quad Y=pH_0,\quad V=|Y|^2,\quad
 {\cal J}=-\mathscr D-q,\qquad \mathscr D=\Delta-X\cdot\nabla .
\]
Here \(H_0\) is a vector, unrelated to the scalar mean curvature \(H\). With \(\nabla H_0\) acting on tangent inputs on the right, one has
\[
 {\cal J}\nu=0,\quad {\cal J}Y=-2a^2 K\nabla Z,\quad
 (\nabla H_0)^\top\nu=\Pi K^\top\nu+a\nabla F/p^2,
 \quad E\nu\otimes\nabla Z=0.                                      \tag{zo.1}
\]
Indeed \(\mathscr D x=b\nu-x,\ \mathscr D p=(1-q)p-ab,\ \nabla F=A X/a\), so \({\cal J}(px)=-2a^2\nabla Z\). Use self-adjointness for the last identity.

## 1. An exact test with two cancellations

For any scalar \(\phi\),
\[
 E\nabla\phi\cdot(\nabla F/p+p K^\top\nu/a)
 = E\nabla\phi\cdot(p K^\top Y-\nabla V/2+V\nabla\log p)
        -2a E\phi \nu\cdot K\nabla Z.                              \tag{zo.2}
\]
To check, pair \({\cal J}Y\) with \(\nu\phi\), using
\({\cal J}(\nu\phi)=-\nu\mathscr D\phi-2A\nabla\phi\).
The result is
\(E\nabla\phi\cdot(\nabla Y)^\top\nu=E\nabla\phi\cdot AY-2a^2 E\phi\,\nu\cdot K\nabla Z\).
Next
\[
 (\nabla Y)^\top\nu=p\Pi K^\top\nu+(\nu\cdot Kx)\nabla p,\quad
 AY/a=p\Pi K^\top Y-\nabla V/2+(Y\cdot Kx)\nabla p .
\]
Substituting \(pKx=Y+\nu/a\) gives (zo.2).

Let \(\theta=\theta(L)\) be \(C^{1,1}\), \(w=\theta'\) with derivatives in the variable L. Set
\[
 \phi=\frac{1-p^{-2}}{2a^2}-\frac{B\theta}{4a^2},
 \qquad h=p^{-2}-pw,\qquad
 D_1=\ell-Ba^2 F,\qquad
 U_* = 1-\frac{B a^2}p +\frac{Ba^2p^2}2 (wD_1-2a^2 w'G).
\]
The main identity is
\[
\begin{aligned}
 & E\left[\frac{2|\nabla Z|^2}{p^4}
       +\frac B{p^4} X\cdot\nabla Z
       + \frac{B\theta}{p^2} \nabla F\cdot\nabla Z\right]
     + a^{-2} E\big[|\nabla H_0|^2-U_*|H_0|^2\big]\\
 &= B E\left[p h\,H_0\cdot K X
      -\frac1a(h X-\theta\nabla Z)\cdot(\nabla H_0)^\top\nu\right]
      -Ba^2 E |H_0|^2 p w\, X\cdot\nabla F .                         \tag{zo.3}
\end{aligned}
\]
The last term is nonpositive for \(B\ge0,\ w\ge0,\ A\succeq0\).

For verification,
\(\nabla\phi=p^{-3}\nabla Z+(B/2)(p^{-3}-w) X\).
The twice-first term on the right of (zo.2), using (zo.1), gives
\[
  2 E p\nabla\phi\cdot K^\top Y
 = -a^{-2} E[p^{-2}Y\cdot{\cal J}Y] +B E p h\, H_0\cdot KX
 = -a^{-2} E[|\nabla H_0|^2-(q+|\nabla\log p|^2)|H_0|^2]
     + B E p h\, H_0\cdot KX .
\]
Next
\[
 (\mathscr D+2\nabla\log p\cdot\nabla)\phi
 =p^{-3}\mathscr D F-a^2p^{-4}|\nabla F|^2
       +\tfrac B2(wD_1-2a^2 w'G) -B a^2 w X\cdot\nabla F/p.
\]
Multiplying by V cancels \(|\nabla\log p|^2\) exactly and then
\(q+(a^2/p)\mathscr D F=1-Ba^2/p\)
cancels the curvature. This explains the odd exponent three: for any power \(p^{-k}\) in the derivative of the F-primitive, the net coefficient on the gradient square is \((1-k)^2/4+2-k=(k-3)^2/4\) before its common weight. Finally
\[
 p\nabla\phi+2a^2\phi\nabla Z
 =(1-B\theta/2)\nabla Z+(B/2)h X .
\]
Use the zero matrix integral in (zo.1), then the normal component in (zo.1) to eliminate \(\Pi K^\top\nu\) in this pairing. The terms containing \(h X\cdot\nabla F\) cancel, leaving (zo.3).

For example the rational choice \(p_0=1+BL/4,\ \theta=(2/B)(1-p_0^{-2})\) (on \(p_0>0\), \(B>0\)) has \(w=p_0^{-3}\) and
\[
 h=-a^2 Z\frac{p_0^2+p_0p+p^2}{p^2p_0^3}.
\]
Thus the derivative error on the right vanishes to first order in the **defect** Z and \(\nabla Z\), not just in the full displacement. This need not mean the first-order term \(E p^{-4}X\cdot\nabla Z\) in (zo.3) vanishes. In particular no estimate of the entire left side by the first positive term alone is asserted.


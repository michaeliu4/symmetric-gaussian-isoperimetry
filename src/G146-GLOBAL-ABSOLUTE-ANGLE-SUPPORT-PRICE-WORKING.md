# G146. A global absolute-angle price for the ordinary support defect

Retain G145 with \(0<b\le .001\), with the centered inverse bound V88. No optimizing-pair or spectral cutoff is assumed. Write \(S=S(x)>0,\ S^2+bx S=1,\ \mathcal D=(s+1)(s-S)^2\), and put
\[
 w=.006+.055\min(q,1),\qquad
 W=\begin{cases}
 .72(2/(1+q))^{5/2},& x\le.1,\ s\le1,\\
 .72s^{-5},& x\le.1,\ 1<s\le2,\\
 0,&\text{otherwise}.
 \end{cases}
\]
Then
\[
 \boxed{\quad .607^2\Lambda\le
 .994\,E[(w+W)G+.003 K+.0001\mathcal D]. \quad}
\]
Only the (small) first weight uses a weighted Gauss price; W is available from R166 when used at the matching pressure node, or V97 against the real angle. This estimate is independent of either interpolation.

**Proof.** Take \(D=M-bZ\) in G145's notation. For each constant ambient L of Frobenius norm one with \(L:D=0\), write \(y=L:\alpha,\ \Gamma=A^2-sx A\). V88 as in T141 gives \(\Lambda\le\sup_L (L:Z)^2/.498\), since \(D\succeq .498 b I\). The zero functional needs no argument. As \(W_0=\alpha+x\nu\nu^\top,\ C_0=EsW_0/Es\) satisfy \(E q\|W_0-C_0\|^2\le5.1 b^2\) by G145, the q-weighted variance of y (unnormalized) is at most \((\sqrt{5.1}+\sqrt{14})^2 b^2<36 b^2\). Also \(|Eq y|\le b\sqrt{.009}+\sqrt{H_0 E qy^2}\), since \(Es y=b L:Z,\ \|Z\|_F^2\le Q\|Z\|_{\rm op}\). Thus \(E q y^2\le37 b^2\) by substitution at that endpoint and monotonicity after division by the unknown.

Set \(m=Es x/Es\le.004,\ \tau=m S(m)\). V95 stability on \(s(x-m)\) gives
\[
 (2-1.25 b)E q(x-m)^2\le (4/3) E K+b E\mathcal D,
\]
using \(s^3\le1.25q+\mathcal D\) by \(S\le1\). Since \(|S'|\le.0005,\ S>.999\), splitting at \(s=.5\) yields
\[
 \|s-S(m)\|_2\le\sqrt{E\mathcal D}
       +.0005[2\sqrt{E q(x-m)^2}+2.01\sqrt{E\mathcal D}].
\]
Consequently \(\|sx-\tau\|_2\le .82\sqrt{E K}+.027\sqrt{E\mathcal D}\). The exact identity
\[
 (1-b\tau)L:Z=E[L:\Gamma+s(sx-\tau)y]
\]
retains the angular prices even when the core is close to a sphere.

Let \(R=E[(w+W)^{-1}]\). On \(x\le.1\) the reciprocal is bounded above by \([1+5(s-1)_++26(s-1)_+^2]/.781\), by the tangent inequality below one, the binomial formula through two and the constant \(1/.061\) thereafter. (Below one use \((2/(1+q))^{5/2}\ge1+5(1-q)/4\).) On \(x>.1\), it is bounded by \(1/.061+155(1-s)_+\), a quadratic comparison after dividing out \(1-s\) on the left. The square root of the probability of this latter event is at most \(10\sqrt{Eqx^2}+\sqrt{H_0}<.04\). We obtain
\[
 R\le \frac{1+5\sqrt{H_0/2}+26H_0}{.781}
           +.04^2/.061+.04\cdot155\sqrt{H_0}<1.334 .
\]
Finally \(\|\Gamma\|_F^2=G\). Apply Cauchy in the last identity with the three asserted weights. The total multiplier is bounded by
\[
 \frac{.607^2}{.498(1-.000004)^2}
 [1.334+.000037(.82^2/.003+.027^2/.0001)]<.994 .
\]
This proves the price including the endpoint cases \(K=0\) or \(\mathcal D=0\).

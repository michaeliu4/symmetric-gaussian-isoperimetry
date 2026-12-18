# S98u. Bounded angular price at every full-rank uppermost convex knot

Let \(k\ge9,\ n=k+1,\ \tau=\tau_{k,k+1},\ r=R_k(\tau),\ R=R_{k+1}(\tau),\ \beta=b_k(\tau),\ \beta_*=b_{k+1}(\tau)\). Suppose a **full-rank** smooth compact centrally symmetric ordinarily volume-stable convex minimizer in ambient n at mass \(\tau\), with \(H=u-b\), occurs at a B058 maximum, including the zero-gap case when the prescribed profile is sharp. Then with \(T=E x\nu^\top,\ M=E\nu\nu^\top,\ C=3-Eq,\ U=Eu\) we have
\[
 W:=E|x-R\nu|^2\le 1+(R-r)^2-r(\beta-b),
 \qquad .4 I\prec R T^{-1/2}MT^{-1/2}\prec(2+2/R^2)I .           \tag{u.1}
\]
Moreover for \(\zeta=.35 R,\ \eta=(R-\zeta)/(R^2-bR+1)\),
\[
 \|(T-\zeta M)^\circ\|_F^2+(U-\zeta-n\eta)^2/n
 \le \frac{1}{4k}E|x-R\nu|^2 .                                    \tag{u.2}
\]
This is a general improvement of Rank R107's price calculation by cropping the actual spectrum *and retaining both endpoints* of the diagonal interval in R98. It is not an assertion of shape rigidity.

**1. Displacement and directional compression.** S98s gives \(b\ge k^{-1/2}-.793 k^{-3/2}\), \(b\le\beta-8g\), where \(g\ge0\) is the B058 maximum. Also \(U\ge r\). Indeed the S59 exterior comparison and B058 §2 give a contradiction for \(U\le r\) if \(g>0\), and for \(U<r\) if \(g=0\), by strict exterior monotonicity. Explicitly, reducing b from \(\beta\) to b at radius r gains at least \(.247\cdot 8g\) in the exterior volume-to-area ratio, whereas \((1-\tau)(1/P-1/J)\le1.66g\), \(P=I_n(\tau), J=j_k(\tau)\).

Set \(e=R^{-2}\le.1,\ B=bR,\ B_*=\beta_*R\). From \(\beta_*>1/\sqrt k,\ \beta\le (1+.413/k)/\sqrt k\) we have
\[
 R^2=k+B_*,\quad 1<B_*\le \beta R<1+1.1e,\quad
 1-.45e<B\le1+1.1e,\quad R(R-r)\le.55 .
\]
To check the bookkeeping, \(\beta R\le(1+.413/9)(R/\sqrt k)\) and \(R/\sqrt k=\sqrt{1+B_*/k}\) first give \(B_*<1.11\) by squaring at 1.11. Hence \(1/k=e/(1-B_*e)<1.125e,\ 1+.5e\le R/\sqrt k\le1+.607e\) by squaring at \(e=.1\) and using convexity of \((1-1.11e)^{-1/2}\); the displayed upper and lower bounds follow by multiplication, since \(.607+.413\cdot1.125\cdot1.0607<1.1\). Also \((R-r)(R+r-\beta)=1-(\beta-\beta_*)R\le1\), and \(r/R>\sqrt{1-1.11e}>.94\), which suffices. Dilation and Cauchy give
\[
 E|x|^2=k+bU,\qquad 2\le C\le 3-(U-b)^2/k\le2+2.32e.
\]
The last bound uses \(U-b\ge R(1-1.66e)\), \(k/R^2\le1-e\); \(C\ge2\) is the ordinary centered constant test. Thus
\[
 W=k+R^2-(2R-b)U\le 1+(R-r)^2-r(\beta-b),
\]
as claimed.

Write \(y/R\) for an eigenvalue of \(T^{-1/2}MT^{-1/2}\); take a unit vector a with \(M a=(y/R)T a\). Then
\[
 W\ge E(x_a-R\nu_a)^2=1+[(1-e)y-(2-Be)]w,\qquad
 w=R\,a^\top T a\ge B/C.
\]
Here the coordinate formula uses \(E xx^\top=I-M+bT\) and the lower bound is S80. Consequently
\[
 y\le Y:=\frac{2-Be+h}{1-e},\qquad
 h=\frac CB\big[(R-r)^2-r(\beta-b)\big]_+,\quad
 0\le h<.71e,\qquad 2\le Y<2+2e .
\]
If \(h>0\) then \(B>1+.17e\), since \(\beta R\ge 1+.5e\) and \(r/R>.94\). The R107 range \(3y/R+R/y\le b+C/b\) gives
\[
 y\ge B/(C+eB^2)>.4,\qquad y\ge.5-1.12 e
\]
by the preceding bounds. This proves (u.1).

**2. Both endpoints.** By the R98 trace interpolation it suffices to show
\[
 [w(1-.35 y)-a_0]^2
 \le \frac{1}{4(1-B_* e)}
 \{1+[(1-e)y-(2-Be)]w\},\qquad
 a_0=R\eta=\frac{.65}{1+(1-B)e},                                  \tag{u.3}
\]
at \(w=w_l=B/(C-2B e y)\) and \(w=w_g=y/(1+e(y^2-By))\). Indeed these are the two R98 endpoints rescaled by R; the trace interpolation sums the right side in braces to W, and \(R^2(1-B_*e)=k\). We use \(.645<a_0\le.65+.073e\).

At \(w_g\) the ratio of the left side to the braces extends through its common zero as
\[
  \frac{[(.35+e a_0)y-a_0]^2}{1+e(y^2-By)} .
\]
Its denominator exceeds \(1-.31e\) by completing the square. The unsquared numerator is between \(-.475-.207e\) and .28: for the lower endpoint use \(y\ge.5-1.12e,\ y>.4\), for the upper use \(y\le2.2\). Thus (u.3) holds at \(w_g\).

Along \(w_l\), \(yw_l=(Cw_l/B-1)/(2e)\) is affine in \(w_l\), so the difference of left and right sides of (u.3) is convex in \(w_l\). It is enough to test the smallest geometric endpoint \(w_g=w_l\) already covered and the upper endpoint \(y=Y\) above. If the true geometric upper endpoint occurs first, it too is already covered. At Y put \(l=w_l(Y)\). Then
\[
 .5+.15e\le l<.74,\qquad h>0\ \Longrightarrow\ l\ge.5+.5e .
\]
Indeed the denominator is at most \(2+2.32e-4B e\) and at least \(2-2(1.11)(.1)(2.2)\). In particular \(0<l(1-.35Y)<a_0\). For \(d_0=.15\) when \(h=0\), \(d_0=.5\) otherwise, we have
\[
 a_0-l(1-.35Y)
 \le .5+.073e+.175(Y-2)-.23d_0e
 \le .5+(.277-.23d_0)e+.195h.
\]
This uses \(Y-2=((2-B)e+h)/(1-e)\). Write \(x=(.277-.23d_0)e+.195h\), so \(0<x<e\). Then
\[
 (1-B_*e)(.5+x)^2\le .25+x-.25e\le .25+.125h\le(1+l h)/4 .
\]
For the penultimate step use \(.277-.23(.15)<.25\) if \(h=0\), and \(.277-.23(.5)+.07(.71)<.25\) otherwise. The last right side is exactly one quarter of the braces of (u.3) at this endpoint. This proves (u.2). The argument uses ordinary stability of this compact convex core only.

**Internal check.** The coordinator independently checked the W identity, feasible diagonal interval from covariance and ordinary S80, rank-dependent endpoints and both interpolation bounds including the common zero at y=1. This is a matrix budget at a full-rank convex uppermost knot, not proof of rigidity there.

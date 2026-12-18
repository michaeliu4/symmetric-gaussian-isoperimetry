# T142. A pressure-normalized trace ratio at paired knots

Under the hypotheses of T141 (in particular a positive maximizing T133 knot, ordinary stability of a smooth compact convex essential factor, and \(0<b\le.065\)), write \(n=d+1,\ A=d\nu,\ H=\operatorname{tr}A=u-b,\ U=Eu,\ a=1/U,\ s=|A|\) and \(p=\kappa_{\max}/s\). Then
\[
 \boxed{\qquad d/U^2<1.578,\qquad
 u/U\le b^2+s(bp+1.257\sqrt{1-p^2}) .\qquad}                       \tag{142.1}
\]
This is a necessary bound, not a pointwise aperture for p. It uses V96's corrected angular tensor but not T141's price of \(\Lambda\). In particular it does not assume any of the V100 spatial multiplier inequalities.

## 1. A direct lower bound on the damped angular loss

Write \(M=EA,\ Z=EA^2,\ Q=Es^2,\ X=1-Q,\ \Lambda=X-ba,\ A_0=a/b\). T133, R139 and V96 give \(.5\le A_0<1,\ X<.0052,\ Z\prec.385 M,\ \|Z\|_{\rm op}<.07\). By T129's S80 estimate
\[
 (2+X)M\succeq b(I-X E\nu\nu^\top),\qquad E\nu\nu^\top\preceq Z/(1-.385b)
\]
(the second also follows by the V95 argument). Hence \(M\succ.498 bI\). Also \(d a^2\le (2+X)A_0\) by taking the trace of the corresponding S80 inequality on \(T=M+b E\nu\nu^\top\), namely \((2+X)T\succeq b(I+2 E\nu\nu^\top)\).

Use \(c=1.11,\ \varphi(t)=t(t-a)^2/(1+ct)\), \(W=E\operatorname{tr}\varphi(A)\), and \(V_M=Q-\|M\|_F^2\). By (135.2) we have
\[
 W/b<1.111(1-A_0).
\]
For \(u_0\ge.498 b,\ t\ge0\) the exact tangent identity reads
\[
 \varphi(t)-\varphi(u_0)-(t-u_0)\varphi'(u_0)
 =\frac{(t-u_0)^2}{c}\left[1-\frac{(1+ca)^2}{(1+cu_0)^2(1+ct)}\right]
 \ \ge\ -2.1(a-.498 b)(t-u_0)^2.
\]
Apply this at each eigenvalue \(u_0\) of M to the spectral measure of A in the corresponding unit eigenvector, average and sum. The tangent term vanishes and the losses add to a multiple of \(V_M\). As \(u_0/(1+cu_0)>.48 b\) this gives
\[
 1.111(1-A_0)>.48\|M-aI\|_F^2-2.1(A_0-.498)V_M .              \tag{142.2}
\]
The choice of matching trace is exact:
\[
 d a^2=1+\|M-aI\|_F^2+V_M-ba+\Lambda-a^2 .
\]
These identities concern moments of A and do not require a principal curvature cutoff.

## 2. The only nontrivial strip

If \(A_0\le.786\), use \(2.0052\cdot.786<1.578\) immediately. Otherwise in V96 notation put \(L=\Lambda/b^2,\ T=b^{-1}E\operatorname{tr}(A(A-aI)^2),\ K_*=EK/b^2,\ H_*=E(s-1)^2(s+1)/b^2\). Then
\[
 L<.306,\quad T<.327,\quad K_*<.341,\quad H_*<.644,\quad
 E\operatorname{tr} A^3/b<1.113 .                                   \tag{142.3}
\]
Indeed \(L\le1.428(1-A_0)\) by (135.3). V96 gives \(T<.70\) and
\[
 T+A_0<1+.065[1.57(T+.014)+1.04\cdot.014+1.119(T+.211)^2+.854].
\]
At \(T=.327,.70\) the right side less \(T+.786\) is below \(-.00069,-.296\), respectively. By convexity \(T<.327\); substituting back gives \(T+A_0<1.113\), which bounds the normalized cubic. V96 now gives \(K_*\le T+.014\) and \(H_*\le L+.014+\sqrt{L(T+.014)}\), as required.

Use \(Y_x=E qx^2/b^2\) for \(x=\operatorname{tr}(A/s)^3\). Repeating V96 §3 gives \(Y_x<1.625\), since
\[
 Y_x\le\frac{(4/3)\cdot.341+.065\cdot.644}{1.918}+
        \frac{(1.113+.065\sqrt{.644Y_x/2})^2}{.9948}.
\]
The right side is below \(1.612\) at \(1.625\), with derivative below one thereafter.

Put \(C=E(sW_0)/Es,\ W_0=A/s+x\nu\nu^\top\). As in T141 (141.2), \(\|C\|_F^2<1.02\) and
\[
 E q\|W_0-C\|_F^2/b^2
 \le(3.574\cdot.341+.065\cdot3.02\cdot.644)/1.918<.702.
\]
Since \(V_M\le E\|A-C\|_F^2\), the triangle inequality gives
\[
 \sqrt{V_M}\le .065(\sqrt{.702}+\sqrt{1.02\cdot.644}+\sqrt{1.625}),\qquad V_M<.0362.
\]
In this strip \(-ba+\Lambda-a^2<0\), so (142.2) yields
\[
 d a^2<1+\frac{1.111}{.48}(1-A_0)
       +.0362\left[1+\frac{2.1}{.48}(A_0-.498)\right].
\]
This decreases in \(A_0\) and is below \(1.578\) at \(.786\). Finally the pointwise inequality follows by Cauchy on the remaining \(d-1\) principal curvatures using \(H=u-b\) and \(a<b\). A sharper pressure-sensitive version keeps \(\min\{(2+X)A_0,\text{last affine expression}\}\) on this strip.

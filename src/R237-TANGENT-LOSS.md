# R237. A pressure-uniform tangent loss for the exterior derivative

In the radius substitution of S98zza §3 fix \(0<b,\ b/2\le a\le b\), and set
\[
 I(t)=\int_0^t\frac r{1+ar}\,dr,\qquad A(t)=\int_0^t\frac{r^2}{(1+ar)^2}\,dr,
 \qquad F(q)=q\int_0^\infty A(t)e^{-bt-t^2/2-qI(t)}dt .
\]
This F differentiates the exterior functional with respect to the curvature variable at a, with squared norm q fixed. Write
\[
 \eta=1+4b/3+b^2/3 .
\]
For \(q=s^2\ge0\) one has
\[
 F(1)+F'(1)(q-1)-F(q)
 \le\frac{4(q-1)^2}{3(\eta+1.5)^2(\eta+1.5q)}
 \le\frac{2(1+\sqrt{1+\eta/1.5})}{3\eta(\eta+1.5)^2}(s-1)^2(s+1).
\]
In particular for \(b\ge.20\) the last factor before \((s-1)^2(s+1)\) is below \(.160\), improving the previous \(.252\). This is an **upper** tangent-loss estimate only. The separate lower sign is still needed when bounding a signed covariance as in S98zy.

**Proof.** Change variables \(w=\sqrt{2I(t)}\). Then \(w\le t,\ dt/dw=w/t+aw\). The subsolution \(t_0=w+aw^2/3\) satisfies \(t_0'\le w/t_0+aw\) by \(1/(1+x)\ge1-x\); hence \(t\ge t_0\) by comparison, since the right side decreases in t and both tend to zero at zero. This yields
\[
 \frac{dt}{dw}\le1+2aw/3+(aw)^2/9\le e^{2aw/3}.
\]
Consequently \(e^{-bt-t^2/2}dt\le e^{-\eta w^2/2}dw\): in addition to \(w^2/2\) the exponent pays at least
\[
 (b-2a/3)w+ab w^2/3+aw^3/3
 \ge [2\sqrt{(b-2a/3)a/3}+ab/3]w^2\ge (2b/3+b^2/6)w^2
\]
by concavity in a and evaluating the endpoints. Also \(t/(1+at)\le w\), by differentiating the squares from zero, whence \(A(t)\le w^3/3\).

Rather than dropping the term with the good sign in the second derivative, use \((2-r)_+\le2e^{-r/2}\) at \(r=qI\):
\[
 -F''(q)\le\int A I(2-qI)_+e^{-bt-t^2/2-qI}dt
 \le\frac13\int_0^\infty w^5 e^{-(\eta+1.5q)w^2/2}\,dw
 =\frac8{3(\eta+1.5q)^3}.
\]
Integrating twice from 1 proves the first inequality; maximize \((1+s)/(\eta+1.5s^2)\) to obtain the second. At \(b=.20\), \(\eta=1.28\) and the coefficient is \(<.15914\); it decreases thereafter.

For instance when \(a\le.138,\ b\ge.20\) and the other hypotheses of S98zzb (B.1) hold, the h coefficient there may therefore be reduced to \(.161\), since \(.138+.160(.138)<.161\). This is independent of any improvements in the aperture, spectral transfer or cubic estimates.
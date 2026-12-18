# S98zzzo. Eliminate the tangent gradient before pricing inverse-frame anisotropy

This is a dimension-independent local lemma, not a rank exclusion. It offers a second use of V204's unpaid tangent column when the ordinary polar completion has an unfavorable gradient coefficient. It does not assume K is symmetric, does not condition on density of normal directions and does not require dividing by the residual gradient.

## 1. A projected inverse inequality

Let \(K=H+J\) be its symmetric and skew parts, \(0<h I\preceq H\preceq M I\), \(\|J\|\le s,\ \|H^{-1/2}JH^{-1/2}\|\le\delta\). These four scalar inequalities suffice. For example V211 supplies \(h=1/i,\ M=\|K\|_{\rm upper}\) and the relative sector in V214. If \(K=(M_0+\Delta)\Sigma^{-1}\) with \(M_0,\Sigma\) symmetric and \(\Sigma>0\), then
\[
 s\le \operatorname{diam} M_0\operatorname{diam}(\Sigma^{-1})/4+
 \|\Delta\|\,\|\Sigma^{-1}\|
\]
is available by centering both matrices at the midpoints of their spectral intervals before taking the commutator.

Let \(\Pi=I-\nu\nu^\top\) be an orthogonal hyperplane projection and \(\Pi e=e,\ |e|=1\). Set \(u=e^\top H e,\ Y=\Pi K e\), and for real m put
\[
 A_m(u)=(h-m)^2+(M/4+h-m)(u-h),\qquad
 B_m(u)=\frac1h\left[\sqrt{A_m(u)/h}
      +\min\left\{\frac{s}{\sqrt h},\
           \frac{M+h}{2\sqrt{Mh}}\delta\sqrt u\right\}\right]^2.
\]
Then
\[
 |K^{-\top}(Y-me)|^2\le B_m(u),\qquad
 (u-m)^2\le |Y-me|^2\le (u-m)^2+
 \left(\sqrt{(M-u)(u-h)}+s\right)^2 . \tag{O.1}
\]
The second sign follows by bounding the variance of H at e. To see the first, write \(P=\Pi(H-mI)e\), \(y=|P|^2\). The chord bound on \(H^{-1}\) and Cauchy for \(H-hI\) give, at \(u>h\),
\[
 h|H^{-1/2}P|^2\le y-\frac{P^\top(H-hI)P}{M}
 \le y-\frac{[y+(m-h)(u-m)]^2}{M(u-h)}
 \le A_m(u).
\]
The key is the exact mixed entry \(P^\top(H-hI)e=y+(m-h)(u-m)\): projection removes no cross term because it acts on P itself. The last inequality completes the square in y, and if \(u=h\) the estimate is immediate.

For the other summand, \(|H^{-1/2}\Pi Je|\le s/\sqrt h\), and also
\[
 |H^{-1/2}\Pi Je|\le\|H^{-1/2}\Pi H^{1/2}\|\delta\sqrt u
 \le\frac{M+h}{2\sqrt{Mh}}\delta\sqrt u .
\]
Indeed the norm of \(I-ab^\top\) with \(b^\top a=1\) is at most \(|a||b|\), by restricting to their span. For \(a=H^{-1/2}\nu,\ b=H^{1/2}\nu\), the chord for \(H^{-1}\) bounds the product squared by \((M+h)^2/(4Mh)\). Finally \((I-H^{-1/2}JH^{-1/2})^{-1}\) is a contraction, and
\(K^{-\top}=H^{-1/2}(I-H^{-1/2}JH^{-1/2})^{-1}H^{-1/2}\), proving (O.1).

## 2. Tangent elimination

Take U=V=0 in S98zzzb §2, \(W=\mathcal W,\ X=X_*,\ D=|X|^2>0,\ e=X/\sqrt D,\ g=B/(2p)\). Retain the whole V204 column, \(T=R_*/D>0\). Before charging the inverse gradient column, suppose the lower form reads
\[
 A|W|^2+C W\cdot X+E-\omega|K^{-\top}W|^2
   +T|\sqrt D\,Y-pW-gX|^2. \tag{O.2}
\]
Thus \(\omega=d_0\sigma^2 p^6\); A does **not** contain its inverse-norm debit. One may still charge the full d-term in \(KX\) in E, keeping the exact cross term in C. No other use of the tangent remainder is allowed.

If \(q=A+Tp^2>\omega/h^2\), let \(m=g+C/(2Tp)\) and \(b_*=\omega/(q-\omega/h^2)\). Then (O.2) divided by D is bounded below by
\[
 \frac ED-\frac{C^2}{4q}+\frac{TpC}{q}(u-g)
       +\frac{TA}{q} L_g(u)
       -\frac{T^2p^2}{q} b_* B_m(u), \tag{O.3}
\]
where \(L_g(u)\) is the lower (respectively upper) bound on \(|Y-ge|^2\) in (O.1) for \(A\ge0\) (respectively \(A<0\)). In particular this can be used even for A negative.

Indeed minimize over the entire ambient space of W, relaxing tangency. The Hessian in the quadratic convention is \(qI-\omega P_0,\ P_0=(K^\top K)^{-1}\preceq h^{-2}I\), so
\[
 (qI-\omega P_0)^{-1}\preceq q^{-1}(I+b_*P_0).
\]
Apply this bound to the linear source \(Tp\sqrt D\,(Y-me)\); the identity part of the resolvent combines exactly with \(T|Y-ge|^2\). Use (O.1) for the remainder. At \(D=0\), use the original zero-column comparison, not (O.3).

There is no pointwise choice of a differentiated field here. The remaining scalar comparison in \(h\le u\le M\) is particularly simple: \((u-g)^2+(M-u)(u-h)\) is affine, \(2s\sqrt{(M-u)(u-h)}\) is concave, and \(B_m(u)\) is concave by monotonicity and concavity of the geometric mean applied to the affine and capped-affine expressions. Thus (O.3) is convex in u. Supporting tangents, split at the crossing in the minimum in \(B_m\), suffice for scalar lower bounds. This is a reusable comparison, separate from the existing rank proofs.

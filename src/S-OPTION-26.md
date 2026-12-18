# S-OPTION-26. Projection variance by distributing one derivative

Use S-OPTION-25 and R266, on the smooth positive pressure core with
\(.20\le b\le.22\). This is a variance estimate only. Keep \(g=.492\), \(P=p-1,\ v=EP^2,\ B_0=F\Sigma^{-1},\ C_0=N-F\Sigma^{-1}F,\ c=\operatorname{tr}C_0=\kappa b^2D\); \(Y\) denotes position, \(\nu\) normal. Then for every constant matrix \(X\) of Hilbert–Schmidt norm 1, **not necessarily symmetric**,
\[
 K\operatorname{Var}(\nu^\top XY)
 < .161+1.50r+1.40D,\quad
 K=\|\Sigma^{-1}\|,\quad r=I((u-gb)(u-a)^2)/(bD).
\]
If \(D\le.04,\ r\le.03\) the bound is \(<.216\).
Consequently \(E|P_Y(P\nu)|^2\), with the orthogonal projection onto position, costs at most the same coefficients times v: indeed \(|EP\nu Y^\top|_{\rm HS}^2\) is the supremum of the squared scalar covariances.

## 1. Integrate the position variable first

Let \(e=\nu-B_0Y,\ Z=\nabla e=A-B_0\Pi,\ s_*=\|\Sigma\|\). Direct expansion using \(EA=F-bN,\ I-N=\Sigma-bF\) gives
\[
 E|Z|_{\rm HS}^2
 = c+\operatorname{tr}\mathcal R-b\operatorname{tr}(C_0F^{-1}C_0)
 \le b^2D(\kappa+\gamma-\lambda)=:\eta^2.
\]
Write \(H=\nu^\top XY-E\nu^\top XY,\ t=\|H\|_2\).
Use \(E Y_j l=E(\nabla l)_j+bE\nu_j l\) against \(l=H(X^\top\nu)_j\). The constant \(B_0:X\) drops; since \(\nabla H=AXY+\Pi X^\top\nu\), this gives exactly
\[
 t^2=E|\Pi X^\top\nu|^2+
 E(\Pi X^\top\nu)\cdot(B_0+Z)\Pi XY+
 E H\{Z:X+((bI-B_0)\nu)\cdot X\nu\}.
\]
Use \(\|\Pi XY\|_2^2\le s_*-t^2\), \(E|X^\top\nu|^2,E|X\nu|^2\le n=\|N\|\), and \(|\Pi X^\top\nu|\le1\) pointwise in the Z term. Hence
\[
 \begin{split}
 t^2 &\le n+(\|B_0\|\sqrt n+\eta)\sqrt{s_*-t^2}
                +(\|bI-B_0\|\sqrt n+\eta)t\\
 &\le n+\sqrt{s_*n}\sqrt{\|B_0\|^2+\|bI-B_0\|^2}
                  +\sqrt{2s_*}\eta . \tag{26.1}
 \end{split}
\]
In particular it is the *centered* mixed variance, not the raw second moment, which is controlled.

## 2. Numerical comparison

Use R266: \(D<.216,\ \kappa<.46,\ \gamma<.604,\ K\le1.074,\ s_*\le1.013\),
\(gbI\preceq U\preceq(a+.168)I\).
Let \(h=(\|U\|-b)_+\le.168\), \(l=.22+h\). By the top summand of the cubic and \(\Sigma^{-1}=I-bU+U^2+\Sigma^{-1/2}C_0\Sigma^{-1/2}\),
\[
 (.508+h/.22)h^2\le KDr,\quad K(1-c)\le1+lh,\quad
 n\le n_*:=1.013l^2+.022264D .
\]
The Sylvester estimate in S25 gives
\(\|B_0-U\|\le s_*K\|U\| c/4<.0006\), so
\(\|B_0\|\le l+.0006,\ \|bI-B_0\|\le\max(.112,h)+.0006\).
Therefore \((\|B_0\|^2+\|bI-B_0\|^2)^{1/2}\le1.135l\):
divide by \(l\) and test the ratios at \(h=0,.168\).
Thus (26.1) yields
\[
 Kt^2\le K(2.135n_*+\sqrt{2s_*}\eta)
 \le .113+.052D+2.054\sqrt{Dr}+.347\sqrt D ,
\]
using \(l^2\le.0484+.608h,\ h^2\le1.074Dr/.508\).
Since \(.113+.347^2/[4(1.40-.052-2.054^2/6)]<.160\), this proves the stated global bound. On the smaller range the cubic forces \(h<.043\), whence \(K<1.014,\ n<.071\); direct substitution in (26.1) gives
\(Kt^2<1.014[.071+\sqrt{1.013(.071)(.2636^2+.1126^2)}+.324(.2)]<.216\).

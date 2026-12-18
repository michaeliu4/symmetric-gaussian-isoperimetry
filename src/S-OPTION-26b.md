# S-OPTION-26b. Use the extremal mixed variance on its own matrix product

On the S26 core with R266 and \(D\le.05,\ r\le.03\), the projection price can use
\[
                 \boxed{\ \delta=.115+.40D+.70r\ }.                  \tag{26b.1}
\]
There is no restriction to symmetric matrices. Two savings matter: insert even stability before pricing the derivative of the position regression, and control the *centered* matrix product by the same maximum that is being estimated.

## 1. A self-improving variance bound

Let \(X\) maximize \(t^2=\operatorname{Var}(\nu^\top XY)\) among \(|X|_{\rm HS}=1\).
Put \(H=\nu^\top XY-m,\ m=X:F,\ d_X=\nu^\top X\nu,\ \Delta=N-aF\).
In S26 §1 use
\[
 0\le\mathcal Q(H)= E H[-2X:A-bd_X+(1+q)m] ,
 \qquad E q H=(1-Q)m-bX:N .
\]
Indeed apply the product rule as in V258 and integrate \(\mathscr L\nu=q\nu\) against position. Hence the final term in the exact \(t^2\) identity of S26 is
\[
 E H(X:A+bd_X)
 \le b E H d_X/2+\tfrac12(\Lambda m^2-bm X:\Delta).
\]
The first summand costs \(b^2t^2/16+E d_X^2\), and the latter square cancels in \(E|\Pi X^\top\nu|^2\). We will have \(F:\Delta\ge0\); thus \(-m X:\Delta\le|F|_{\rm HS}|\Delta|_{\rm HS}/2\) by the lower eigenvalue of the symmetrized rank-one product. Also \(|F|_{\rm HS}^2\le s_*\), \(|\Delta|_{\rm HS}^2\le\|F\| bD\gamma\), since \(\Delta=GF,\ \operatorname{tr}GFG^\top=bD\gamma\).

For the remaining derivative insert \(\Pi A=\Pi(B_0\Pi+Z)\), with \(Z=A-B_0\Pi\) as in S26. Write \(J=(X^\top\nu)\otimes(XY)\).
Here \(|E J|_{\rm HS}\le\|F\|\) and crucially
\[
 E|J-EJ|_{\rm HS}^2\le t^2 .
\]
Indeed each entry uses two directions, the corresponding column and row of X. Bound its variance by their squared lengths times \(t^2\), then sum. Since \(E Z=-b C_0,\ \nu^\top Z=-\nu^\top B_0\Pi\), one has
\[
 |E(\Pi Z)|_{\rm HS}\le bc+\sqrt n\|\Pi B_0^\top\nu\|_2,\qquad
 \|\Pi Z\|_2^2+\|\Pi B_0^\top\nu\|_2^2\le\eta^2,
\]
where \(n=\|N\|\) and \(\eta=b\sqrt{D(\kappa+\gamma-\lambda)}\).
In the first estimate use matrix Cauchy on the mean of \(\nu\otimes(\Pi B_0^\top\nu)\).
Thus \(E J:\Pi Z\le bc\|F\|+\eta\sqrt{t^2+n\|F\|^2}\), retaining the complementary projections together. The estimate becomes
\[
 (1-b^2/16)t^2
 \le n+\|B_0\|\sqrt{n(s_*-t^2)}+
   bc\|F\|+\eta\sqrt{t^2+n\|F\|^2}
   +s_*\Lambda/2+\tfrac b4\sqrt{s_*\|F\| bD\gamma}.             \tag{26b.2}
\]

## 2. Spectral price

Use \(e_0=.022264,\ c\le e_0D,\ h=(\|U\|-b)_+,\ l=.22+h\). Then
\[
 \|F\|\le l,\quad n\le l^2+c,\quad K(1-c)\le1+lh .
\]
Indeed \(\Sigma^{-1}\succeq I-bU+U^2\), so use the operator norms of \(U^{1/2}\Sigma U^{1/2}\) and \(U\Sigma U\), respectively, using that \(x^j/(1-bx+x^2)\) increases for \(0\le x<1,\ j=1,2\), and \(l\ge b\). We have
\[
 h<.035,\qquad K<1.011.
\]
If \(h>0\), translate the S25 cube by \(a\omega\), giving
\[
 \frac{(.508+h/.22)(h-.22\omega)_+^2}{K}
 \le .508\omega^2+D(r-.9394\omega-.75\omega^2).
\]
Here \(\gamma>.458\) by S23, and \(g+.579\gamma>.75\).
At \(h=.035,\omega=.031\), even with K replaced by \((1+lh)/(1-.05e_0)\) the left exceeds the right by more than .000027 and increases thereafter. Taking \(\omega=.78h\) now gives
\[
 r\ge R(h):=.9394(.78)h+.75(.78h)^2
 +20 h^2[(.508+h/.22)(1-.22(.78))^2/1.011-.508(.78)^2].
\]
The bracket is positive. \(R(.035)>.02972,\ R'(.035)<1.042\); its coefficients are nonnegative. Thus \(.939h-.70r<.939(.035)-.70(.02972)\).

For the claimed trace sign note that \(B_0\Sigma=F\) and \(\Sigma=I+(b-a)F-\Delta,\ B_0F=N-C_0\). Consequently
\[
 (1-a(b-a)) F:\Delta
 = B_0:\Delta+(b-a)(|\Delta|^2-C_0:\Delta)-(B_0\Delta):\Delta.
\]
Here \(B_0:\Delta=bD\gamma-G:C_0\) by \(B_0=G+aI-C_0F^{-1}\) and \(\operatorname{tr}\Delta=0\).
The right side divided by bD is positive already with \(\|G\|\le .20\) (R266), \(|\Delta|_{\rm HS}<.27,\ \|B_0\|<.256\):
\(.458(1-.256(.255))-(.20+.22(.27))(.46)(.22)>0\).
Finally \(\lambda>.095\): R266 gives \(X_{\rm shell}\ge\gamma-.063\) by maximizing the upper price \(E(l)\), whereas T223.2 gives \(X_{\rm shell}^2\le2\lambda(1-\lambda/\gamma)\). The comparison already fails at \((\gamma,\lambda)=(.458,.095)\) and the discrepancy increases in \(\gamma\) and as \(\lambda\) decreases.

## 3. Finish the numerical comparison

Test (26b.2) at \(t^2=\delta/K\) (this argument is strictly increasing on the left minus right above this threshold since \(\eta<.049\) and \(t>.33\)). Use \(s_*-t^2\le.90,\ t^2\le.156,\ n<.067,\ \|B_0\|\le l+.10c\), by S26 and \(K\le1.011\). At that threshold (26b.2) would imply
\[
 \begin{split}
 \delta\le\frac{1.011}{1-.0484/16}
 \{&(1+\sqrt{.90})(.0484+.475h)
 +e_0D[1+\sqrt{.90}/2+.10\sqrt{.90(.067)}+.22(.255)]\\
 &+1.013(.306)(.0484)D/2\\
 &+\sqrt D[.22\sqrt{(.46+.604-.095)(.156+.067(.255)^2)}
            +.055\sqrt{1.013(.255)(.22)(.604)}]\}\\
 &< .09565+.939h+.043D+.0983\sqrt D .
 \end{split}
\]
Here \(l\sqrt{l^2+c}\le l^2+c/2\). But
\(.09565+.939(.035)-.70(.02972)+.0983^2/[4(.40-.043)]<.1145\).
Thus \(Kt^2<\delta\), as claimed.
# S-OPTION-27. Price the normal part of the affine error via curvature covariance

**Optional only.** Under the stated G309 ordinary smooth contact hypotheses and conclusions, hence \(.20\le b\le.22,\ 0<D<.0676,\ r+\alpha<.05,\ .458<\gamma<.542,\ k=\kappa<.46\), set
\[
 m=1-\nu^\top B_0Y,\qquad Z=E m^2/\epsilon,\qquad
 \epsilon=b^2D,\ B_0=F\Sigma^{-1},\ c=\operatorname{tr}C_0=k\epsilon .
\]
Then
\[
 \boxed{Z\le .135+1.31r+.18(k-.2)+.428(\lambda-.24).}
\]
This estimates the error in S26a or V278; it makes no terminal exclusion claim.

### 1. Tangent to the pressure ellipse

By (309.1)–(309.2), \(\mathcal N<.01725,\ 2w\le.051(\gamma-\lambda)\), and the last square-root term in (309.2) is at most .00385. Thus \(X=.25(1-v/D)+\gamma/2-s\) from T246, \(v/D\le b^2\lambda/2\), satisfies
\[
 X\ge .949\gamma+.067\lambda-.022.
\]
Use the tangent \(.86X-.43^2\le X^2\le 2\lambda(1-\lambda/\gamma)
 \le .96\lambda+.1352\gamma\)
from T223, tangent at \(\lambda/\gamma=.26\). Consequently \(.90238\lambda\ge.68094\gamma-.20382\); since \(\gamma\ge g-.073k,\ g=.492\),
\[
                    \lambda\ge .145-.056k.                       \tag{27.1}
\]

### 2. Hold back part of the radial variance

Use V278's symmetric predictor \(M=\operatorname{Sym}B_0\), \(n=1-\nu^\top MY,\ H=Y^\top MY,\ f=\nu^\top M\nu,\ T=\operatorname{Var}H\). Take \(u=.186,\ p_*=u-(1-u)^2/4>0\). Then, instead of using all T to cancel the cross in (278.2), retain
\[
\begin{split}
 \operatorname{Cov}(H,f)-\operatorname{Var}f
 &\le u(T+\operatorname{Cov}(H,f))-p_*T\\
 &\le 2u(c_s-En^2)+\frac{u^2 b^2}{4p_*}\operatorname{Var}n .
\end{split}
\]
Indeed the first step completes the centered f square; the second uses the drift identity in V278, then Young on \(-ub\operatorname{Cov}(H,n)\). Since \(2+2u-u^2(.0484)/(4p_*)>2.3513\), (278.2) gives
\[
 2.3513 E n^2\le 2d_M-(1-c)Q_n+2u c_s+2c^2.                        \tag{27.2}
\]

### 3. Noncommuting traces

Use S26b §2's first translated cubic (not its narrower numerical conclusion): for \(h=(\rho-b)_+,\ \rho=\|U\|\), at \(\omega=.042\),
\[
 \frac{(.508+h/.22)(h-.22\omega)_+^2(1-.022264D)}{1+(.22+h)h}
 \le .508\omega^2+D(r-.9394\omega-.75\omega^2).
\]
The left increases in h; at h=.056 the gap against the right at \(D=.0676,r=.05\) exceeds .000119, so \(h<.056,\ K<1.017\). Thus \(\rho/b\le1.28\) and, by S25's Sylvester estimate and \(y\ge .9618-.992D\),
\[
 B_m=B_0-aI,\quad \|B_m\|\le .508b+.10c<.112 .
\]
Write \(W=B_0-M\). In G306's skew estimate use the actual diameter of U instead of \(\rho\) in the commutator, giving
\[
 |W|_{\rm HS}\le K^2 s_*^2(\rho-gb)c/2\le .09 c,\qquad c_s\le c+.00821c^2.
\]
For \(d_M\) the apparent linear skew price is quadratic: \(B_m(N-C_0)=S(U-aI)U^2S\) is symmetric, so the cross against W only sees \(B_m C_0\). With \(\|N\|\le1\) this gives
\[
\begin{split}
 d_M &\le E|B_m\nu|^2 +(.09^2+2\cdot .09\cdot.112)c^2\\
 &\le I(x^2(x-a)^2)+(.508b)^2c+.053c^2\\
 &\le b^2[g^2(D-c)+(1.28+g)rD]+(.508b)^2c+.053c^2 .
\end{split}
\]
Here \(x\) is the spectral variable of U. Finally let \(M_*=B_0:(N-aF)/(bD)\).
Using \(N-aF=B_mF+C_0\), zero trace and G302's nonnegative diagonal weights,
\[
 M_*=g(1-c/D)+r+B_m:C_0/(bD)\ge g+r-b^2 k .
\]
By G306 also \(M_*\le\gamma+.508b^2k<.554\). Since \(Q_n/\epsilon=M_*-(1-c)\lambda\), (27.2) now implies
\[
 2.3513 E n^2/\epsilon
 \le 2g^2-g+2.544r+\lambda+(.372+.0499488)k+.035D.
\]
Indeed \(.0484(1-2g^2+2(.508)^2)=.0499488\), and the remainder costs at most
\([(.106+.372(.00821)+2)(.46)+.554](.022264)D\).

By S26, \(E(\nu^\top W Y)^2\le s_*(.161+1.5r+1.4D)|W|_{\rm HS}^2<(.053c)^2\), since \(W:F=0\). Also \(E n^2/\epsilon\le c_s/\epsilon<.46001\). Thus replacing \(n\) by \(m\) on the left costs at most \(.0372 k\sqrt D+.000068D\le .0009k+.178D\) after Young. Use \(.213D\le .491r\) by G309. The final comparison with \(2.3513(-.00372+1.31r+.18k+.428\lambda)\) has positive r coefficient, and by (27.1) its constant and k coefficients are respectively greater than .000046 and .000029. This proves the displayed bound.
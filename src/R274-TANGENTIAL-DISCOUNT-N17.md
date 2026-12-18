# R274. Trade the tangential radius for curvature slack at the bottom knot

Under R273's assumptions at \(n=17,\ d=16,\ 0<b\le .254\), suppose additionally \(u\ge1.34\) and \(\lambda_1(L)\ge.876\) on odd functions. Then
\[
                   \boxed{\quad \lambda_{18}(L)>1.58 .\quad}
\]
Both extra inputs hold at the hypothetical bottom 16/17 contact of S98zzza (use its initial R273 gap, **not** the present estimate, in obtaining the lower spectral floor). This note is a spectral improvement, not a contact exclusion.

### 1. Partial tangential discount

Retain the R273 notation \(Q,V,\sigma,\lambda,U,f,g,e,h,t=|Y|^2,\ X=Y-u\nu\). Choose now \(\sigma=.58,\ \lambda=1.58,\ D=19,\ m=1-\sigma=.42\), and
\[
 T=u^2+.6|X|^2=t-.4|X|^2,\qquad h=1/\sqrt{\max(T,7)}.
\]
Here T is local to the proof and has no connection to the cubic moment T. In the R273 contradiction keep the full curvature margin
\[
 \mathcal B=qI-2A^2+(h^{-1}-b)A,\qquad
 \mathcal B\succeq0 \quad\text{since }h^{-1}\ge u.
\]
The lower bound on the diagonal coefficient subtracted inside \(Q(V)\) is
\[
 \boxed{\quad (m h^2-|\nabla h|^2)I+h^2\mathcal B
 \ \succeq\ [A_0-B_0 T+\omega(h^2-D^{-1})^2]I,\quad
 A_0=2m/D,\ B_0=m/D^2,\ \omega=2.10.\quad}                         \tag{274.1}
\]
When \(T\le7\), use the constant h and \(T\ge1.34^2\): the margin even dropping \(\mathcal B\) exceeds .00078. When \(T>7\), write \(R=\sqrt T,\ k=\|A\|_{\rm op}\). By \(\nabla u=AX\),
\[
 T^2|\nabla h|^2\le\frac{(.6+.4u k)^2}{.6}(1-u^2/T).
\]
It suffices to dominate this last expression by \(T\,\lambda_{\min}(\mathcal B)+(mT-\omega)(1-T/D)^2\), by the exact tangent formula for \(m/T\).

If \(2k>R-b\), then \(\lambda_{\min}(\mathcal B)\ge k(R-u)\), using concavity of the eigenvalue polynomial and \(q\ge k^2,\ k\le u-b\). The first term suffices since \(.45 R\le k\le R\) and
\[
 \frac{(R+u)(.6+.4u k)^2}{.6 R^4 k}
 \le\frac2{.6}\left(\frac{.8}{T^2}+\frac{.48}T+.16\right)<1 .
\]

If \(2k\le R-b\), use \(\mathcal B\succeq qI\). Set \(H=u-b\). The exact dimension gives \(q\ge H^2/16+(16/15)(k-H/16)^2\). Completing the square in \(k-H/16\),
\[
 \frac{(.6+.4uk)^2}{.6}(1-u^2/T)-Tq
 \le \frac{(.6+.025uH)^2}{.6/(1-u^2/T)-.15u^2/T}-TH^2/16
 \le\frac{(.6+.025u^2)^2}{.6}-T(u-.254)^2/16.
\]
The first expression on the right is taken by continuity if \(T=u^2\). The last expression decreases with u since its derivative is at most \(u(.1+.00417T)-T(u-.254)/8<0\). At \(u=1.34\) and \(T\ge10\) it is negative; on \(7\le T\le10\) it is below \(.178<(.42\cdot7-2.10)(1-10/19)^2\). This proves (274.1).

### 2. Recover the discounted gradient using position

As in R273 assume \(\lambda_{18}\le\lambda\) and impose the 17 centering conditions on the first 18 odd modes. Equations (273.2–4), retaining the extra curvature term and using (274.1), give
\[
       0\le \frac{\sigma-e}{16}-A_0(\lambda-e)+B_0 E T|\nabla f|^2
         - D^{-1} E\nabla f\cdot\nabla g+\frac1{4\omega} E|\nabla g|^2 . \tag{274.2}
\]
Set \(\beta=.876,\ \rho=\lambda-\beta=.704\). Spectrally,
\[
 E g^2\le\rho e,\quad E\nabla f\cdot\nabla g\ge\beta e,\quad
 E|\nabla g|^2\le\beta\rho e
\]
since \(\theta(\lambda-\theta)\) decreases for \(\theta\ge\beta\). By the R273 compression, \(Et f^2<30\), using \(b^2+4\lambda<6.385\).

Write \(Z=E f X\cdot\nabla f,\ z=E u f^2\). Pair \(\mathscr Dt/2=d+bu-t\) with \(f^2\) and \(fg\). Then
\[
 Etf^2=d+bz+2Z,\qquad
 Etfg=d e+E[f(bug+X\cdot\nabla g)]+E g X\cdot\nabla f .
\]
Consequently \(9z\le Etf^2+4.5^2\) gives \(bz\le j(36.25+2Z)\) with \(j=.02905>.254/(9-.254)\) (the bracket is nonnegative by the same inequality). By tangent-normal Cauchy the absolute value of the central expectation in \(Etfg\) is at most \(\sqrt{30(\beta+.065)\rho e}\).

Insert both identities into (273.5) with \(Uf=\sigma f-g\) and subtract the discount \(.4 E|X|^2|\nabla f|^2\). For \(\sigma_0=\sigma+\lambda j\), complete a square on \(E(2\sigma_0 f-g)X\cdot\nabla f\) against the discount, obtaining
\[
 E T|\nabla f|^2\le\lambda(d+36.25j)-d e+
    \sqrt{30(\beta+.065)\rho e}
      +\frac{4\sigma_0^2-(4\sigma_0-\rho)e}{1.6}.
\]
In (274.2) the constant, square-root coefficient and linear coefficient in e are respectively bounded above by
\[
\begin{aligned}
 &\sigma/16-\lambda A_0+B_0[\lambda(d+36.25j)+4\sigma_0^2/1.6]<-.001115,\\
 &B_0\sqrt{30(\beta+.065)\rho}<.005187,\\
 &-1/16+A_0-B_0[d+(4\sigma_0-\rho)/1.6]-\beta/D+\beta\rho/(4\omega)<-.01090 .
\end{aligned}
\]
The resulting quadratic in \(\sqrt e\) has negative discriminant. This contradiction proves the gap.
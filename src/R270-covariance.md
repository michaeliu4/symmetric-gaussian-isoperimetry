# R270. A compensated normal multiplier for the reciprocal polar

Use T224, R265 and V272 notation on a smooth compact convex centrally symmetric stationary positive core with ordinary even stability. No eigenvalue gap, pressure range or shape-deficit bound is needed for the main inequality. Set
\[
 S=\Sigma^{1/2},\quad U=S^{-1}FS^{-1},\quad C=N-F\Sigma^{-1}F,\quad c=\operatorname{tr}C=\kappa b^2 D,\quad
 L=F\Sigma^{-1},\quad G=NF^{-1}-aI,\quad H=G^\top G,
\]
\[
 P=p-1,\quad v=EP^2,\quad\Psi=E(q/p^2),\quad Q=Eq,\quad
 \Delta=E(A/p)-M,\quad \mathcal N=E|G\nu|^2/D,\quad \epsilon=b^2D>0.
\]
The norm \(\|\cdot\|\) is operator norm and \(|\cdot|\) is Hilbert–Schmidt. The cross involving \(H\) and the cross from the fit of A in the reciprocal square should *not* be estimated separately. The natural fit here is neither J nor the least-squares fit of A; it is the regression L of the **normal** on the position.

### 1. The two costs cancel on high axes

For \(s>0\) form the scalar polynomial
\[
 f_s(x)=x(x-a)-2s(x+a).
\]
Let \(K\ge\|\Sigma^{-1}\|,\ T\ge\|\Sigma\|,\ \beta\ge b\|F^{-1}\|,\ m\ge\|G\|,\ \rho\ge\|U\|,\ L_-\le\lambda_{\min}(\operatorname{Sym}L),\ L_+\ge\|L\|\). Then
\[
\begin{split}
 H:\Delta \le{}&s[\Psi-Q+(\kappa+\gamma-\lambda)\epsilon-b\operatorname{tr}CF^{-1}C+vK(1-c)]\\
 &+v (m^2/(4s)-L_-)_+D[(3-Q)\gamma-2\mathcal N]\\
 &+\sqrt{vD}\left[
 \sqrt{\mathcal N}\left(\sqrt{TK}\max_{\operatorname{spec} U}|f_s|+Kc\right)
 +2s(L_++a)\frac c{\sqrt D}\sqrt{K+\beta^2 c/b^2}\right].
\end{split} \tag{270.1}
\]
The first square and the covariance estimates alone only require T224's moment identities. The factor \(-2\mathcal N\) uses ordinary stability.

Indeed \(L(I-N)=M+bC\), and
\[
 E|A-L\Pi|^2=Q-1+c+b\operatorname{tr}NF^{-1}N-b\operatorname{tr}CF^{-1}C.
\]
This follows by expanding \(L(I-N)L^\top=F\Sigma^{-1}F-bL F L^\top\), \(NF^{-1}=L+CF^{-1}\). The T224.3 completion with L, valid for **any** deterministic fit, gives
\[
 H:\Delta\le s[\Psi-Q+E|A-L\Pi|^2]+(v/4s)|H-2sL|^2+
 EP\,\langle(H-2sL)\nu,L\nu\rangle .
\]
Here \(|L|^2\le K(1-c)\). R27's position-normal row Gram is \((FD_0+D_0F)/2\succeq0\) for \(D_0=(3-Q)F-b(I+2N)\). Testing on each eigenvector of \(D_0\) and using \(F\succ0\) gives
\[
 bI\preceq(3-Q)F-2bN,
 \qquad |G|^2\le D[(3-Q)\gamma-2\mathcal N].
\]
Thus use \(H:L\ge L_-|G|^2,\ |H|^2\le m^2|G|^2\).

For the covariance add \(2sa^2\) inside the brackets, which costs zero since \(EP=0\), and use the **exact** pointwise factorization
\[
 \langle(H-2sL)\nu,L\nu\rangle+2sa^2
 =\langle G\nu,[f_s(L)+C\Sigma^{-1}]\nu\rangle
    +2s\langle CF^{-1}\nu,(L+aI)\nu\rangle.
\]
In fact \(GL=(L-aI)L+C\Sigma^{-1}\); hence no inverse-F cost is incurred on the potentially large quadratic term. Finally \(f_s(L)=S f_s(U)S^{-1}\) and
\[
 E|CF^{-1}\nu|^2=\operatorname{tr}C(\Sigma^{-1}+F^{-1}CF^{-1})C
 \le c^2(K+\beta^2c/b^2).
\]
Cauchy proves (270.1).

### 2. Scalar use

If \(U\preceq(a+h)I\) and \(a\le B,\ h\ge2s\), one may simply use
\[
 \max|f_s|\le\max\{(B+2s)^2/4+2s B,\ h(B+h)-2s(h+2B)\},
\]
by the vertex, endpoints and monotonicity. The choice \(s\) which balances the two endpoints both fits the high pressure error and almost annihilates its normal covariance.

When \(\Psi-Q\le\Lambda-Kv\) (e.g. V271 with \(3/(1+D)-.5\ge K\)), \(v\le\lambda\epsilon/2\), and \(2b\,\operatorname{Sym}G\succeq-\zeta I\), insert (270.1) in the softened deterministic square of R265 with \(0<u\le1\). If \(\mathcal N\le V\), \(m_1\ge(m^2/(8s)-L_-/2)_+\), and \(2u^2 b\lambda m_1\le u(2-u)\), this gives
\[
\begin{split}
 \gamma-X &\le u(2-u)V + [(1-u)^2+u\zeta]\gamma
 +u^2bs(\kappa+\gamma) \\
 &\quad+[u^2 b m_1 D((3-Q)\gamma-2V)-u\zeta-y b^2/2]\lambda \\
 &\quad+u^2\sqrt{\lambda/2}\left[\sqrt V(\sqrt{TK}\max|f_s|+Kc)
 +2s(L_++a)(c/\sqrt D)\sqrt{K+\beta^2c/b^2}\right].
\end{split} \tag{270.2}
\]
The terms containing \(\mathcal N\) must be grouped **before** using V. For \(s_{\rm odd}+\gamma/2=(1-v/D)/4+\gamma-X\), the charge \(yb^2/2\) may be increased to \((y/2+1/8)b^2\) by combining \(-v/(4D)\) with the original \( -y(\Lambda-v)/D\) for \(y\ge1/4\). This is a structural estimate only, not an exclusion.
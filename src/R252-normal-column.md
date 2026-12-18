# R252-normal-column. A fit on the discarded normal slot at pressure .12

In the setting of R251-contraction, and using its conclusions (251.1), one has
\[
                            c<.95\epsilon.                            \tag{252.1}
\]
This suffices for G299b after Transport T255. The idea is to retain the part of the ambient fit which is **orthogonal** to the derivative fit, then control the only adverse component by its own even variation. We give full details, using the identities, not the numerical hypotheses, of R248-affine-loss.

## 1. Keep D in the fit

Keep \(g=.497,\ e=.0144(1.28)=.018432,\ B_m=F\Sigma^{-1}-aI\), and all normalizations of R251. Use
\[
 D<.119,\ t<.560,\ \lambda<.269,\ \gamma<.536,\ c<1.28\epsilon.
\]
Then \(c/D\le e,\ c<.002194,\ \delta<.06671\) by R251 §1 and
\[
 R/\epsilon=\gamma-\lambda\ge g-1.503e-.269+
                 \frac{(g-e)^2D}{1-g}>.200+.455D .
\]
In (251.2), \(h<.661,\ S_0<.838,\ m>.985\), and testing \(j=1.11\) gives \(L<.745\), strictly positive gap \(>.005\) in the j estimate (use the unrounded h there). Hence \(j<1.11\), where \(j=E(\theta-a)^2/\epsilon\). With \(Y=\operatorname{Var}(A+\theta\nu\nu^\top)/\epsilon\) this gives
\[
 1.985 Y\le1.833+.1944j+.48\sqrt{.269j/2}+1.48\sqrt{D Y}.
\]
In particular \(Y<1.44\); also by \(1.48\sqrt{D Y}\le2.35 D+.234Y\),
\[
 Y\le 1.048+1.343D+.112j+.101\sqrt j.                              \tag{252.2}
\]
The operators from R251 satisfy
\[
 \rho=\|U\|<.2204,\quad \|\Sigma^{-1}\|<1.06,\quad
 \|N\|\le1.004\rho^2+c<.052,\quad\|B_m\|<.104 .
\]
Indeed start with \(K=1.15\) in \(\rho\le .12+(.12 D\delta K)^{1/3}\), improve \(K\) by \(K\le(1+\rho^2)/(1-c)\) to 1.06, and repeat, using \(\|\Sigma\|<1.004\) for the similarity. Here \(N=F\Sigma^{-1}F+C_0\). Thus
\[
 L_0=M(I-N)^{-1}=F\Sigma^{-1}-bC_0(I-N)^{-1},\quad \|L_0\|<.228,
 \qquad \|B_m^\top-B_m\|<.120c
\]
(the last as a weak inequality if \(c=0\)). For the last bound conjugate the commutator of \(U\) and \(\Sigma^{-1}\) as in R248; its norm is at most \(\rho(1.06)c/2\) before conjugation.

## 2. The scalar normal fluctuation

Set
\[
 f=\nu^\top B_m\nu,\quad Z_2=E f^2/\epsilon,\quad
 \sigma^2=\operatorname{Var}f/\epsilon,\qquad n=E|B_m\nu|^2/\epsilon .
\]
As in R248 §2, \(n\ge g^2(1-e)>.242\) and \(|Ef|/\sqrt\epsilon<.201\). Indeed the latter identity is
\(Ef=I(u(u-a)^2)-ac+B_m:C_0\), so use
\(\sqrt{.119}(.497+.06671+.104\cdot .12\cdot1.28)<.201\)
for the upper bound, and discard the first term for the lower.

Apply ordinary even stability to \(f-Ef\). Since \((m^2-q)_+\le2m|s-m|\), the error in using \(1+m^2>1.97\) is bounded by
\(2\sqrt{.838}(.104+.201\sqrt{.0144\cdot .119})\sigma<.206\sigma\)
after division by \(\epsilon\), with the usual weak inequality at zero. Write
\(\mathcal E=E|A-L_0\Pi|_{\rm HS}^2\le\epsilon Y\).
Using \(\nabla f=A(B_m+B_m^\top)\nu,\ A=A\Pi\) yields
\[
 \frac{\|\nabla f\|_2}{2\sqrt\epsilon}
 \le .228\sqrt{n-Z_2}+.104\sqrt{1.44}+.060(1.28)\sqrt{.0144\cdot .119}
 <.228\sqrt{n-Z_2}+.128.
\]
Here \(n-Z_2=E|\Pi B_m\nu|^2/\epsilon\). Consequently
\[
 1.97\sigma^2\le4(.228\sqrt{n-Z_2}+.128)^2+.206\sigma .
\]
Use the affine upper bounds on the two square roots, at \(n-Z_2=.30^2\) and \(\sigma^2=.336^2\). This gives
\[
 1.6634\sigma^2\le .597056(n-Z_2)+.135165,\qquad
 Z_2\le.154+.265(n-.242),
\]
the last by \(Z_2\le \sigma^2+.201^2\).

## 3. Orthogonal columns

For \(\xi=(\theta I-L_0)\nu\), orthogonality of the optimal fit gives
\[
 \epsilon Y=\mathcal E+E|\xi|^2-|E\xi\nu^\top|_{\rm HS}^2
 \ge\mathcal E+.948 E|\xi|^2 .
\]
Indeed \(A+\theta\nu\nu^\top-L_0=(A-L_0\Pi)+\xi\nu^\top\) has pointwise orthogonal columns in this tangent/normal split and \(E(A-L_0\Pi)=0\); use matrix Cauchy for the last term. Replacing \(L_0\) by \(B_m+aI\) changes \(\xi/\sqrt\epsilon\) in \(L^2\) by at most
\[
 \frac{bc\sqrt{\|N\|}}{(1-\|N\|)\sqrt\epsilon}
 \le .12(1.28)\sqrt{.0144\cdot.119}\sqrt{.052}/.948<.00153 .
\]
By \(|x-d|^2\ge.99|x|^2-99|d|^2\) we have
\[
 Y\ge\mathcal E/\epsilon+.938(j+n-2\sqrt{j Z_2})-.0003.
\]
Use (252.2) and maximize in \(\sqrt j\):
\[
 \frac{\mathcal E}{\epsilon}
 \le 1.0483+1.343D+\frac{(.938\sqrt{Z_2}+.0505)^2}{.826}-.938 n
 \le 1.0483+1.343D-.014 .
\]
After substituting the affine bound on \(Z_2\), the last two terms in the middle are decreasing for \(n\ge.242\) and at .242 are below \(-.0148\). Now use (246.2) as in R251, keeping the D term on both sides:
\[
 \frac c\epsilon\le
 \frac{1.0483+1.343D-.014-.200-.455D}{1-2.04(.002194)}
 <.95 .
\]
The argument prices normal fluctuation and tangent error under the **same** centered test; the latter is not spent again.